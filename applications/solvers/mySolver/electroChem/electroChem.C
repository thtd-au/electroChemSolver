#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "localEulerDdtScheme.H"
#include "fvcSmooth.H"
#include "reactionManager.H"
#include "potentialManager.H"
#include "currentManager.H"
#include "OSspecific.H"
#include <fstream>
#include <chrono>
#include <iomanip>
#include <sstream>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient reactive electrochemical transport with independently selectable"
        " potential and fast-equilibrium models on a moving mesh."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    // Only needed by the solver time loop, not postProcess.H.
    const bool profilingLog = (profilingLogMode != "false");
    const bool profilingEnabled = profilingPrint || profilingLog;
    #include "createUfIfPresent.H"
    turbulence->validate();

    if (!LTS)
    {
        #include "CourantNo.H"
        #include "setInitialDeltaT.H"
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    const auto updatePotentialOutput = [&](const bool fieldWriteTime)
    // Read-only diagnostics; do not touch output-only fields between writes.
    {
        if (fieldWriteTime && (writeE || writeRelE))
        {
            const scalarField& charge = potentialMgr.chargeResidual();
            const scalarField& scale = potentialMgr.chargeScale();
            forAll(charge, celli)
            {
                if (writeE) E[celli] = charge[celli];
                if (writeRelE)
                    relE[celli] = mag(charge[celli])/max(scale[celli], SMALL);
            }
            if (writeE) E.correctBoundaryConditions();
            if (writeRelE) relE.correctBoundaryConditions();
        }
        if (printGradPhiE || (fieldWriteTime && writeGradPhiE))
        {
            gradPhiE = fvc::grad(phiE);
        }
        if (printKappa || printJDiff
         || (fieldWriteTime && (writeKappa || writeJDiff)))
        {
            potentialMgr.refreshDiagnosticCurrent();
            if (printKappa || (fieldWriteTime && writeKappa))
                kappaOutput = potentialMgr.conductivityField();
            if (printJDiff || (fieldWriteTime && writeJDiff))
                jDiffOutput = potentialMgr.diffusionCurrentField();
        }
    };

    // Initial diagnostic snapshot. Never alter the initial transport/potential state.
    potentialMgr.evaluateConstraint();
    // The first snapshot is explicitly written at t=0 when requested.
    updatePotentialOutput(runTime.value() == 0.0);
    if (runTime.value() == 0.0)
    {
        if (writeE) E.write();
        if (writeRelE) relE.write();
        if (writeGradPhiE) gradPhiE.write();
        if (writeKappa) kappaOutput.write();
        if (writeJDiff) jDiffOutput.write();
        // phiE already exists at t=0 as the solver's MUST_READ input.
    }

    // Profiling uses wall-clock elapsed time, not CPU time. Each rank measures
    // its own work; global maxima are reduced before master writes the log.
    // Profiling and Picard log switches are initialized in createFields.H.
    using ProfileClock = std::chrono::steady_clock;
    const auto profileNow = []() -> ProfileClock::time_point
    {
        return ProfileClock::now();
    };
    const auto profileSeconds = [](const ProfileClock::time_point& t) -> scalar
    {
        return std::chrono::duration_cast<std::chrono::duration<scalar>>
        (ProfileClock::now() - t).count();
    };
    // Timers are inclusive at the call-site; `other` is the uninstrumented
    // remainder of the outer iteration. Values are local until reduced.
    const label nProfileSections = 7;
    const char* profileNames[] =
    {"current", "kinetics", "transport", "constraints", "potential",
     "equilibrium", "reports"};
    scalarList profileTotals(nProfileSections, 0.0);
    labelList profileCalls(nProfileSections, 0);
    scalar profileOuterTotal = 0.0;
    label profileOuterCalls = 0;
    const auto appendLogRow = [&](const fileName& path,
        const std::string& header, const std::string& line)
    {
        if (!Pstream::master()) return;
        std::ifstream previous(path.c_str());
        const bool empty = !previous.good()
            || previous.peek() == std::ifstream::traits_type::eof();
        previous.close();
        std::ofstream output(path.c_str(), std::ios::app);
        if (!output)
            FatalErrorInFunction << "Cannot open log file " << path
                << exit(FatalError);
        if (empty) output << header << '\n';
        output << line << '\n';
        output.flush();
        if (!output)
            FatalErrorInFunction << "Cannot write log file " << path
                << exit(FatalError);
    };
    if (profilingLog && Pstream::master())
        mkDir(runTime.globalPath()/"postProcessing"/"profiling");

    Info<< "\nStarting time loop\n" << endl;

    label equilibriumFallbackEvents = 0;
    label equilibriumFallbackRecovered = 0;
    label equilibriumFallbackRetries = 0;
    label equilibriumFallbackZeroAccepts = 0;
    label equilibriumFallbackTimeSteps = 0;
    label picardTimeSteps = 0;
    label picardMaxUsed = 0;
    scalar picardTotalUsed = 0.0;
    label electroneutralityMaxUsed = 0;
    scalar electroneutralityTotalUsed = 0.0;
    label equilibriumMaxUsed = 0;
    scalar equilibriumTotalUsed = 0.0;
    label currentMaxUsed = 0;
    scalar currentTotalUsed = 0.0;

    while (runTime.run())
    {
        #include "readDyMControls.H"

        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        else
        {
            #include "CourantNo.H"
            #include "setDeltaT.H"
        }

        ++runTime;
        const auto profileStepStart = profileNow();
        scalarList profileStepSections(nProfileSections, 0.0);
        labelList profileStepCalls(nProfileSections, 0);
        scalar profileStepOuter = 0.0;


        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                // Do any mesh changes
                mesh.controlledUpdate();

                if (mesh.changing())
                {
                    MRF.update();

                    if (correctPhi)
                    {
                        // Calculate absolute flux
                        // from the mapped surface velocity
                        phi = mesh.Sf() & Uf();

                        #include "correctPhi.H"

                        // Make the flux relative to the mesh motion
                        fvc::makeRelative(phi, U);
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            #include "UEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                laminarTransport.correct();
                turbulence->correct();
            }
        }

        label equilibriumFallbackEventsThisStep = 0;

        // --- Coupled electrochemical Picard loop
        const dictionary& picardDict = mesh.solutionDict().subDict("Picard");
        const label maxPicardIter = picardDict.get<label>("maxIter");
        const dictionary& transportPicard = picardDict.subDict("transport");
        const dictionary fallbackControls =
            picardDict.subDict("equilibrium").optionalSubDict("fallback");
        const bool equilibriumFallbackEnabled =
            fallbackControls.lookupOrDefault<bool>("enabled", false);
        const scalar equilibriumFallbackReduction =
            fallbackControls.lookupOrDefault<scalar>("reduction", 0.5);
        const label equilibriumFallbackMaxRetries =
            fallbackControls.lookupOrDefault<label>("maxRetries", 8);
        if (equilibriumFallbackEnabled
         && (equilibriumFallbackReduction <= 0
          || equilibriumFallbackReduction >= 1
          || !std::isfinite(equilibriumFallbackReduction)
          || equilibriumFallbackMaxRetries < 0))
            FatalIOErrorInFunction(fallbackControls)
                << "EQ fallback requires 0 < reduction < 1 and maxRetries >= 0"
                << exit(FatalIOError);
        const scalar negativeConcentrationTolerance = transportPicard.get<scalar>("negativeConcentrationTolerance");

        if (negativeConcentrationTolerance < 0.0)
        {
            FatalIOErrorInFunction(transportPicard)
                << "negativeConcentrationTolerance must be >= 0"
                << exit(FatalIOError);
        }

        if (maxPicardIter <= 0)
        {
            FatalIOErrorInFunction(picardDict)
                << "Picard/maxIter must be positive, found "
                << maxPicardIter
                << exit(FatalIOError);
        }

        // Initialize fast-equilibrium pseudo-sources from the selected guess.
        // Only fully accepted states are eligible for lastAccepted history.
        // phiE is deliberately NOT reset: it starts from the previously
        // converged physical-time value read/retained by the solver.
        reactionMgr.readOutputControls();
        reactionMgr.resetEquilibriumSources();

        // Retained across cEqn.H include scope and all Picard sweeps.
        scalarList cPreMin(c.size(), 0.0);
        scalarList cPreMean(c.size(), 0.0);
        scalarList cPreMax(c.size(), 0.0);

        bool electroChemConverged = false;
        label testedPicardStates = 0;
        label electroneutralityLastFailed = 0;
        label equilibriumLastFailed = 0;
        label currentLastFailed = 0;
        bool lastCurrentOK = false, lastEquilibriumOK = false;
        bool lastElectroneutralityOK = false;

        for (label picardI = 0; picardI < maxPicardIter; ++picardI)
        {
            testedPicardStates = picardI + 1;
            const auto profileOuterStart = profileNow();
            scalarList profileIterationSections(nProfileSections, 0.0);
            const auto profileRecord = [&](const label section,
                const ProfileClock::time_point& start)
            {
                if (profilingEnabled)
                {
                    const scalar dt = profileSeconds(start);
                    profileTotals[section] += dt;
                    profileStepSections[section] += dt;
                    profileIterationSections[section] += dt;
                    ++profileCalls[section];
                    ++profileStepCalls[section];
                }
            };


            if (picardOutputLevel(runTime.controlDict()) >= 0)
                Info<< "Picard state " << testedPicardStates
                    << '/' << maxPicardIter << nl;

            // Solve electrode metal potentials at frozen phiE, then freeze
            // the shared face currents for the complete species sweep.
            const auto profileCurrentStart = profileNow();
            currentMgr.correct();
            profileRecord(0, profileCurrentStart);

            // One common kinetic state for the complete species sweep.
            const auto profileKineticStart = profileNow();
            reactionMgr.updateKineticRates();
            profileRecord(1, profileKineticStart);

            // A retained lambda is only an initial guess. Its first complete
            // transport must be feasible before any constraints are evaluated.
            const bool safeguardInitialGuess = picardI == 0
                && reactionMgr.usingAcceptedEquilibriumGuess();
            const bool safeguardEquilibriumCorrection =
                equilibriumFallbackEnabled && picardI > 0
                && reactionMgr.hasEquilibriumCorrection();
            PtrList<volScalarField> transportStart
            (
                (safeguardInitialGuess || safeguardEquilibriumCorrection)
              ? c.size() : 0
            );
            forAll(transportStart, i)
                transportStart.set
                (
                    i,
                    new volScalarField
                    (
                        IOobject(c[i].name(), runTime.timeName(), mesh,
                            IOobject::NO_READ, IOobject::NO_WRITE, false),
                        c[i]
                    )
                );

            scalar initialGuessScale = 1.0;
            label initialGuessBacktracks = 0;
            scalar equilibriumRetryScale = 1.0;
            label equilibriumRetries = 0;
            bool fallbackStarted = false;
            word fallbackSpecies;
            scalar fallbackMinimum = 0;
            for (;;)
            {
                const bool permitInitialGuessRetry = safeguardInitialGuess
                    && initialGuessScale > 0;
                const bool permitEquilibriumRetry =
                    safeguardEquilibriumCorrection && equilibriumRetryScale > 0;
                bool transportGuessRejected = false;

                // cEqn also supplies S_i = V/aP_i to reactionMgr. Current,
                // potential and kinetic rates stay frozen across retries.
                if (picardOutputLevel(runTime.controlDict()) >= 1)
                    Info<< "  Transport:" << nl;
                const auto profileTransportStart = profileNow();
                #include "cEqn.H"
                profileRecord(2, profileTransportStart);
                if (!transportGuessRejected)
                {
                    if (fallbackStarted)
                    {
                        ++equilibriumFallbackRecovered;
                        if (equilibriumRetryScale == 0)
                            ++equilibriumFallbackZeroAccepts;
                        Info<< "    EQ transport fallback: recovered "
                            << fallbackSpecies << " min(c)=" << fallbackMinimum
                            << " mol/m3, accepted correction scale="
                            << equilibriumRetryScale << ", retries="
                            << equilibriumRetries << nl;
                    }
                    break;
                }

                // Roll back EVERY species, including boundary values. Keep
                // physical oldTime fields intact; this is not a new timestep.
                forAll(transportStart, i)
                {
                    c[i].primitiveFieldRef() = transportStart[i].primitiveField();
                    forAll(c[i].boundaryField(), patchi)
                        c[i].boundaryFieldRef()[patchi]
                            == transportStart[i].boundaryField()[patchi];
                }
                if (safeguardEquilibriumCorrection)
                {
                    if (!fallbackStarted)
                    {
                        fallbackStarted = true;
                        ++equilibriumFallbackEvents;
                        ++equilibriumFallbackEventsThisStep;
                    }
                    ++equilibriumRetries;
                    ++equilibriumFallbackRetries;
                    equilibriumRetryScale =
                        equilibriumRetries <= equilibriumFallbackMaxRetries
                      ? equilibriumRetryScale*equilibriumFallbackReduction
                      : scalar(0);
                    reactionMgr.scaleLastEquilibriumCorrection(equilibriumRetryScale);
                    if (picardOutputLevel(runTime.controlDict()) >= 0)
                        Info<< "    EQ transport fallback: rejected "
                            << fallbackSpecies << " min(c)=" << fallbackMinimum
                            << ", retry correction scale="
                            << equilibriumRetryScale << nl;
                    continue;
                }
                // At most eight halvings, then retry the original zero guess.
                // If zero also fails, cEqn retains its original fatal check.
                initialGuessScale = ++initialGuessBacktracks <= 8
                    ? scalar(0.5)*initialGuessScale : scalar(0);
                reactionMgr.scaleInitialEquilibriumGuess(initialGuessScale);
                Info<< "    Retrying initial transport with lambda = "
                    << initialGuessScale << " * lastAccepted" << nl;
            }

            // Both constraints are evaluated on this SAME transported state.
            const auto profileConstraintStart = profileNow();
            reactionMgr.evaluateEquilibrium();
            potentialMgr.evaluateConstraint();
            if (currentMgr.requiresPotentialCoupling())
                potentialMgr.refreshConstraintCurrent();
            currentMgr.evaluateConstraint();
            profileRecord(3, profileConstraintStart);

            const bool currentOK = currentMgr.converged();
            const bool equilibriumOK = reactionMgr.equilibriumConverged();
            const bool electroneutralityOK = potentialMgr.converged();
            lastCurrentOK = currentOK;
            lastEquilibriumOK = equilibriumOK;
            lastElectroneutralityOK = electroneutralityOK;
            if (!electroneutralityOK) electroneutralityLastFailed = testedPicardStates;
            if (!equilibriumOK) equilibriumLastFailed = testedPicardStates;
            if (!currentOK) currentLastFailed = testedPicardStates;

            const bool finalState = picardI == maxPicardIter - 1;
            const bool constraintsOK = equilibriumOK && electroneutralityOK && currentOK;

            // Keep each constraint report adjacent to its applied correction.
            const auto profileReportStart = profileNow();
            currentMgr.report();
            potentialMgr.report();
            profileRecord(6, profileReportStart);
            if ((!electroneutralityOK || !currentOK) && !finalState)
            {
                const auto profilePotentialStart = profileNow();
                potentialMgr.correct(!currentOK);
                profileRecord(4, profilePotentialStart);
            }

            reactionMgr.reportEquilibrium();
            if (!equilibriumOK && !finalState)
            {
                const auto profileEquilibriumStart = profileNow();
                reactionMgr.correctEquilibrium();
                profileRecord(5, profileEquilibriumStart);
            }
            else
                reactionMgr.reportNoEquilibriumCorrection
                (equilibriumOK ? "equilibrium converged" : "maxIter reached");

            if (profilingEnabled)
            {
                const scalar outerDt = profileSeconds(profileOuterStart);
                profileOuterTotal += outerDt;
                profileStepOuter += outerDt;
                ++profileOuterCalls;
                scalar other = outerDt;
                forAll(profileIterationSections, si)
                    other -= profileIterationSections[si];
                // MPI collective: slowest rank determines elapsed work cost.
                scalarList times(profileIterationSections);
                forAll(times, si) reduce(times[si], maxOp<scalar>());
                scalar maxOuter = outerDt;
                scalar maxOther = other;
                reduce(maxOuter, maxOp<scalar>());
                reduce(maxOther, maxOp<scalar>());
                if (profilingLog && Pstream::master())
                {
                    std::ostringstream row;
                    row << std::setprecision(12) << runTime.value() << ' '
                        << testedPicardStates << ' ' << maxOuter;
                    forAll(times, si) row << ' ' << times[si];
                    row << ' ' << maxOther;
                    appendLogRow
                    (
                        runTime.globalPath()/"postProcessing"/"profiling"/"iterations.dat",
                        "# time picard outerWall_s current_s kinetics_s transport_s constraints_s potential_s equilibrium_s reports_s other_s",
                        row.str()
                    );
                }
            }
            if (constraintsOK)
            {
                reactionMgr.acceptEquilibriumSources();
                electroChemConverged = true;
                break;
            }
            // Never apply a correction without a following tested transport.
            if (finalState) break;

            // Any lambda/phiE correction is intentionally followed by the
            // next complete cEqn transport before either constraint is tested.
        }

        if (!electroChemConverged)
        {
            Info<< "Picard: FAILED in " << testedPicardStates
                << " iterations at time " << runTime.timeName() << nl
                << "  BV=" << (lastCurrentOK ? "PASS" : "FAIL")
                << ", EN=" << (lastElectroneutralityOK ? "PASS" : "FAIL")
                << ", EQ=" << (lastEquilibriumOK ? "PASS" : "FAIL") << nl;
            Info<< "Last Picard correction history:" << nl;
            currentMgr.reportCorrectionHistory();
            potentialMgr.reportCorrectionHistory();
            reactionMgr.reportCorrectionHistory();
            currentMgr.writeFailureSnapshot(mesh);
            Info<< nl
                << "Final electrochemical constraint state after "
                << testedPicardStates << " transported states:" << nl;
            reactionMgr.reportEquilibrium();
            potentialMgr.report();
            currentMgr.report();

            FatalErrorInFunction
                << "Electrochemical Picard loop failed to converge after "
                << testedPicardStates << " transported-and-tested states at time "
                << runTime.timeName() << nl
                << "No untested final lambda or phiE correction was applied."
                << exit(FatalError);
        }

        if (picardOutputLevel(runTime.controlDict()) < 0)
            Info<< "Picard: converged in " << testedPicardStates
                << " iterations" << nl;
        ++picardTimeSteps;
        if (equilibriumFallbackEventsThisStep) ++equilibriumFallbackTimeSteps;
        picardMaxUsed = max(picardMaxUsed, testedPicardStates);
        picardTotalUsed += testedPicardStates;
        // First state in the final uninterrupted sequence of passing states.
        // A constraint passing throughout the timestep uses one tested state.
        if (potentialMgr.active())
        {
            const label used = electroneutralityLastFailed + 1;
            electroneutralityMaxUsed = max(electroneutralityMaxUsed, used);
            electroneutralityTotalUsed += used;
        }
        if (reactionMgr.nEquilibriumReactions())
        {
            const label used = equilibriumLastFailed + 1;
            equilibriumMaxUsed = max(equilibriumMaxUsed, used);
            equilibriumTotalUsed += used;
        }

        if (currentMgr.requiresPotentialCoupling())
        {
            const label used = currentLastFailed + 1;
            currentMaxUsed = max(currentMaxUsed, used);
            currentTotalUsed += used;
        }

        updatePotentialOutput(runTime.writeTime());
        // Accepted-state internal-cell statistics; means are volume weighted.
        const auto printScalarStats = [&](const word& name,
            const scalarField& values, const char* units)
        {
            Info<< "  " << name << " min/mean/max [" << units << "]: "
                << gMin(values) << " / "
                << gSum(values*mesh.V())/gSum(mesh.V()) << " / "
                << gMax(values) << nl;
        };
        const auto printVectorStats = [&](const word& name,
            const vectorField& values, const boolList& directions, const char* units)
        {
            Info<< "  " << name << " components:" << nl;
            for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
            {
                if (!directions[cmpt]) continue;
                const word componentName(name + "_" + word(cmpt == 0 ? "x" : cmpt == 1 ? "y" : "z"));
                const scalarField componentValues(values.component(cmpt));
                printScalarStats(componentName, componentValues, units);
            }
        };
        bool printElectrodePotentialStats = false;
        if (runTime.controlDict().found("potential"))
        {
            const dictionary& d = runTime.controlDict().subDict("potential");
            if (d.found("print") && currentMgr.requiresPotentialCoupling())
            {
                const dictionary& p = d.subDict("print");
                printElectrodePotentialStats =
                    p.getOrDefault<Switch>("phiS", false)
                 || p.getOrDefault<Switch>("Eeq", false)
                 || p.getOrDefault<Switch>("eta", false)
                 || p.getOrDefault<Switch>("cellVoltage", false)
                 || p.getOrDefault<Switch>("voltageBudget", false)
                 || p.getOrDefault<Switch>("Eref", false)
                 || p.getOrDefault<Switch>("etaRef", false);
            }
        }
        if (printPhiE || printGradPhiE || printKappa || printJDiff
         || printElectrodePotentialStats)
        {
            Info<< "Potential field statistics:" << nl;
            if (printPhiE) printScalarStats("phiE", phiE.primitiveField(), "V");
            if (printGradPhiE) printVectorStats("gradPhiE", gradPhiE.primitiveField(), printGradPhiEDirections, "V/m");
            if (printKappa) printScalarStats("kappa", kappaOutput.primitiveField(), "S/m");
            if (printJDiff) printVectorStats("jDiff", jDiffOutput.primitiveField(), printJDiffDirections, "A/m2");
        }

        currentMgr.writeDiagnostics();
        currentMgr.writeElectrodeCurrent();

        // Optional summary of the final transport state before clipping.
        if (printCFieldsBeforeClipping)
        {
            Info<< "Concentrations before clipping (final Picard sweep):" << nl;
            forAll(c, i)
            {
                if (i == inertIndex) continue; // inert species is reconstructed later
                Info<< "  " << c[i].name() << " min/mean/max = "
                    << cPreMin[i] << " / " << cPreMean[i]
                    << " / " << cPreMax[i] << " mol/m3" << nl;
            }
        }
        #include "YEqn.H"
        #include "diagnostics.H"

        runTime.write();

        // Accepted-state Picard summary at the selected log cadence.
        // Only master appends to the case-global file.
        if (Pstream::master()
         && (picardLogMode == "every"
          || (picardLogMode == "writeInterval" && runTime.writeTime())))
        {
            const fileName picardDir
                (runTime.globalPath()/"postProcessing"/"picard");
            mkDir(picardDir);
            std::ostringstream row;
            row << std::setprecision(12) << runTime.value() << ' '
                // Counts are the first sweeps of the final passing sequences.
                << (reactionMgr.nEquilibriumReactions()
                    ? equilibriumLastFailed + 1 : 0) << ' '
                << (potentialMgr.active()
                    ? electroneutralityLastFailed + 1 : 0) << ' '
                << (currentMgr.requiresPotentialCoupling()
                    ? currentLastFailed + 1 : 0) << ' '
                << testedPicardStates << ' ' << runTime.elapsedCpuTime();
            appendLogRow
            (
                picardDir/"picard.dat",
                "# time EqPicardIter ENPicardIter BVPicardIter totalPicardIter runTime",
                row.str()
            );
        }

        if (profilingEnabled)
        {
            scalar stepWall = profileSeconds(profileStepStart);
            scalar maxOuter = profileStepOuter;
            reduce(stepWall, maxOp<scalar>());
            reduce(maxOuter, maxOp<scalar>());
            scalarList maxSections(profileStepSections);
            forAll(maxSections, si)
                reduce(maxSections[si], maxOp<scalar>());
            if (Pstream::master())
            {
                std::ostringstream row;
                row << std::setprecision(12) << runTime.value() << ' '
                    << testedPicardStates << ' ' << stepWall << ' '
                    << maxOuter;
                forAll(maxSections, si) row << ' ' << maxSections[si];
                if (profilingLog) appendLogRow
                (
                    runTime.globalPath()/"postProcessing"/"profiling"/"timesteps.dat",
                    "# time picard stepWall_s outerWall_s current_s kinetics_s transport_s constraints_s potential_s equilibrium_s reports_s",
                    row.str()
                );
                if (profilingPrint)
                {
                    Info<< "Profiling: timestep wall=" << stepWall
                        << " s, Picard wall=" << maxOuter << " s" << nl;
                    forAll(maxSections, si)
                        Info<< "    " << profileNames[si] << ": "
                            << maxSections[si] << " s (local calls "
                            << profileStepCalls[si] << ") " << nl;
                }
            }
        }
        runTime.printExecutionTime(Info);
    }

    Info<< "Equilibrium transport fallback summary:" << nl
        << "    events triggered: " << equilibriumFallbackEvents << nl
        << "    completed timesteps using fallback: "
        << equilibriumFallbackTimeSteps << nl
        << "    recovered events: " << equilibriumFallbackRecovered << nl
        << "    rejected transport trials: " << equilibriumFallbackRetries << nl
        << "    accepted with zero correction: "
        << equilibriumFallbackZeroAccepts << nl;

    Info<< "Picard iteration summary:" << nl
        << "    completed timesteps: " << picardTimeSteps << nl
        << "    max iterations used: " << picardMaxUsed << nl;
    if (picardTimeSteps)
        Info<< "    mean iterations used: "
            << picardTotalUsed/scalar(picardTimeSteps) << nl;
    else Info<< "    mean iterations used: n/a (no completed timesteps)" << nl;

    const auto reportConstraintIterations = [&](const char* name,
        const bool active, const label maxUsed, const scalar totalUsed)
    {
        Info<< name << ':' << nl;
        if (!active) Info<< "    inactive" << nl;
        else if (!picardTimeSteps) Info<< "    no completed timesteps" << nl;
        else Info<< "    max iterations used: " << maxUsed << nl
            << "    mean iterations used: " << totalUsed/scalar(picardTimeSteps) << nl;
    };
    reportConstraintIterations("electroneutrality", potentialMgr.active(),
        electroneutralityMaxUsed, electroneutralityTotalUsed);
    reportConstraintIterations("equilibrium", reactionMgr.nEquilibriumReactions() > 0,
        equilibriumMaxUsed, equilibriumTotalUsed);
    reportConstraintIterations("ButlerVolmer", currentMgr.requiresPotentialCoupling(),
        currentMaxUsed, currentTotalUsed);

    if (profilingPrint)
    {
        Info<< "Profiling cumulative local work (seconds, calls):" << nl;
        forAll(profileTotals, si)
            Info<< "    " << profileNames[si] << ": " << profileTotals[si]
                << " s / " << profileCalls[si] << " calls" << nl;
        Info<< "    Picard: " << profileOuterTotal << " s / "
            << profileOuterCalls << " iterations" << nl;
    }
    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //

