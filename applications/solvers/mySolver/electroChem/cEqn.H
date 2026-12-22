// cEqn.H -- PotentialReaction reactive Nernst-Planck transport

surfaceScalarField gradPhiEFlux
(
    IOobject
    (
        "gradPhiEFlux",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", phiE.dimensions()*dimLength, 0.0)
);

if (potentialMgr.active())
{
    gradPhiEFlux = fvc::snGrad(phiE)*mesh.magSf();
}

// Kinetic rates are frozen for the complete species sweep and are updated
// exactly once by electroChem.C before this include is entered.

reactionMgr.beginTransportDiagnostics();

forAll(c, i)
{
    if (i == inertIndex)
    {
        continue;
    }

    volScalarField& ci = c[i];

    const volScalarField& Di = effectiveDiffusivities[i];

    const scalar zi = transportChargeNumbers[i];

    surfaceScalarField migrationFlux
    (
        IOobject
        (
            "migrationFlux_" + species[i],
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh, dimensionedScalar
        (
            "zero",
            (Di.dimensions()*Fdim.dimensions()
              /(Rgas.dimensions()*T.dimensions())*ci.dimensions())
             *gradPhiEFlux.dimensions(),
            0.0
        )
    );
    // Skip the expensive interpolation for neutral species and whenever the
    // potential model is inactive. Leave a dimensionally correct zero flux,
    // preserving the unchanged transport-equation assembly below.
    if (potentialMgr.active() && mag(zi) > SMALL)
    {
        migrationFlux =
            fvc::interpolate(Di*zi*Fdim/(Rgas*T)*ci)*gradPhiEFlux;
    }

    // Keep the split source on every transport sweep: it costs only local
    // array bookkeeping, and permits source attribution on an unexpected crash
    // even when regular conservation diagnostics are switched off.
    tmp<volScalarField> tReactionSource = reactionMgr.source
    (
        i,
        &RcKinetic[i],
        &RcEquilibrium[i]
    );

    // Store the total reaction source for post-convergence diagnostics.
    // Split snapshots use the same frozen kinetic rates and lambda as this solve.
    Rc[i] = tReactionSource();

    // Evaluate the explicit migration source once, using this sweep's
    // frozen concentration and potential. Retain it for failure analysis.
    tmp<volScalarField> tMigrationSource(fvc::div(migrationFlux));
    const scalarField cBeforeSolve(ci.primitiveField());

    // Optional positive sink diagonal for kinetic source stabilization.
    // rhsCorrection preserves the exact frozen reaction source at cBeforeSolve.
    scalarField implicitRhs;
    tmp<volScalarField> tImplicitSink
    (
        reactionMgr.implicitConsumption(i, implicitRhs)
    );
    volScalarField implicitRhsField
    (
        IOobject
        (
            "implicitRhs_" + species[i], runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        dimensionedScalar("zero", dimMoles/dimVolume/dimTime, 0.0)
    );
    implicitRhsField.primitiveFieldRef() = implicitRhs;

    // Retain the options matrix from this assembly for failure-only accounting.
    // It is evaluated exactly once, as in the original equation.
    tmp<fvScalarMatrix> tOptions(fvOptions(ci));

    // Standard runtime boundary evaluation at a controlled point after
    // the frozen source has been registered. No custom BC type is named.
    // Only offset fields need this extra phase. The scoped registry
    // marker permits collectives exclusively during this evaluation.
    if (!jumpOwners[i].empty())
    {
        ci.correctBoundaryConditions();
        const fvScalarMatrix& opt = tOptions();
        scalar optionMagnitude = sum(mag(opt.source()));
        if (opt.hasDiag()) optionMagnitude += sum(mag(opt.diag()));
        bool hasOptions = optionMagnitude > 0 || opt.hasUpper() || opt.hasLower();
        reduce(hasOptions, orOp<bool>());
        {
            IOdictionary phase
            (
                IOobject("speciesBoundaryUpdate", runTime.timeName(), mesh,
                         IOobject::NO_READ, IOobject::NO_WRITE, true)
            );
            if (!phase.registered())
                FatalErrorInFunction << "Cannot register species assembly phase"
                    << exit(FatalError);
            phase.add("field", ci.name());
            phase.add("potentialActive", Switch(potentialMgr.active()));
            phase.add("localTimeStepping", Switch(LTS));
            phase.add("speciesOptions", Switch(hasOptions));
            phase.add("meshChanging", Switch(mesh.changing() || mesh.moving()));
            const word timeScheme(mesh.ddtScheme("ddt(" + ci.name() + ")"));
            phase.add("timeScheme", timeScheme);

            // Supply generic local assembly data. No dependency on the
            // particular runtime boundary type or on the reaction model.
            phase.add("phiName", phi.name());
            phase.add("volumeSourceRate",
                sum(tReactionSource().primitiveField()*mesh.V()));
            scalarList wallDiffusionRates(mesh.boundary().size(), 0.0);
            forAll(mesh.boundary(), p)
            {
                if (mesh.boundaryMesh()[p].coupled()
                 || !mesh.boundary()[p].size()) continue;
                const tmp<scalarField> grad = ci.boundaryField()[p].snGrad();
                wallDiffusionRates[p] = sum
                (
                    Di.boundaryField()[p]*grad()
                   *mesh.magSf().boundaryField()[p]
                );
            }
            phase.add("wallDiffusionRates", wallDiffusionRates);

            // Explicit standard virtual call on every rank, including
            // zero-sized owner patches. No reductions during subsequent
            // ordinary BC evaluation/linear solves.
            const labelList& owners = jumpOwners[i];
            phase.add("offsetOwners", owners);
            forAll(owners, k)
            {
                ci.boundaryFieldRef()[owners[k]].updateCoeffs();
                // Fail closed on an old library that would count S on every pair.
                if (k == 0 && owners.size() > 1 && !phase.found("offsetGroupApplied"))
                    FatalErrorInFunction << ci.name()
                        << ": first offset BC did not coordinate multiple pairs. "
                        << "Check BC types and rebuild the loaded library."
                        << exit(FatalError);
            }
        }
        ci.correctBoundaryConditions();
    }

    // Retain original operator matrices for general conservation output.
    tmp<fvScalarMatrix> tAdvective(fvm::div(phi, ci));
    tmp<fvScalarMatrix> tLaplacian(fvm::laplacian(Di, ci));

    fvScalarMatrix ciEqn
    (
        fvm::ddt(ci)
      + tAdvective()
     ==
        tLaplacian()
      + tMigrationSource()
      + tReactionSource()
      + tOptions()
      + implicitRhsField
      - fvm::Sp(tImplicitSink(), ci)
    );

    if (!diagConservationActive)
    {
        tAdvective.clear();
        tLaplacian.clear();
    }
    ciEqn.relax();
    fvOptions.constrain(ciEqn);

    // S_i = V/aP_i must come from the final constrained transport matrix.
    reactionMgr.setTransportResponse(i, ciEqn);

    dictionary transportControls(ciEqn.solverDict(ci.name()));
    transportControls.set("log", reactionMgr.transportLogLevel());
    const auto transportPerformance = ciEqn.solve(transportControls);
    const label picardLevel = picardOutputLevel(runTime.controlDict());
    if (picardLevel >= 1)
    {
        // The equation solver's own logging is suppressed in favour of a
        // consistently formatted line for every transported species.
        Info<< "    " << species[i] << ' '
            << transportControls.get<word>("solver")
            << ": Initial residual = " << transportPerformance.initialResidual()
            << ", Final residual = " << transportPerformance.finalResidual()
            << ", No Iterations " << transportPerformance.nIterations();
        if (picardLevel >= 2)
            Info<< ", converged=" << transportPerformance.converged();
        Info<< nl;
    }
    if (reactionMgr.equilibriumDiagnostics())
    {
        Pout<< "EQDIAG linearSolve species=" << species[i]
            << " initialResidual=" << transportPerformance.initialResidual()
            << " finalResidual=" << transportPerformance.finalResidual()
            << " iterations=" << transportPerformance.nIterations()
            << " converged=" << transportPerformance.converged() << nl;
    }

    if (diagConservationActive)
    {
        const tmp<surfaceScalarField> adv(tAdvective().flux());
        const tmp<surfaceScalarField> diff(tLaplacian().flux());
        vectorField& rates = speciesBoundaryFlux[i];
        rates.setSize(mesh.boundary().size(), vector::zero);
        forAll(mesh.boundary(), p)
        {
            // Processor interfaces cancel in the global domain integral.
            // Cyclic boundary faces are included; do not assume cancellation.
            if (isA<processorPolyPatch>(mesh.boundaryMesh()[p])) continue;
            rates[p] = vector
            (
                sum(adv().boundaryField()[p]),
               -sum(diff().boundaryField()[p]),
               -sum(migrationFlux.boundaryField()[p])
            );
            reduce(rates[p], sumOp<vector>());
        }
        speciesImplicitRate[i] = gSum(tImplicitSink().primitiveField()
            *(cBeforeSolve - ci.primitiveField())*mesh.V());
    }

    fvOptions.correct(ci);
    ci.correctBoundaryConditions();

    // Inspect before clipping or the existing fatal negativity check.
    reactionMgr.reportTransportDiagnostics(i);

    if (printCFieldsBeforeClipping)
    {
        cPreMin[i] = gMin(ci.primitiveField());
        cPreMean[i] = gSum(ci.primitiveField()*mesh.V())/gSum(mesh.V());
        cPreMax[i] = gMax(ci.primitiveField());
    }

    const scalar minCi = gMin(ci.primitiveField());

    if (minCi < -negativeConcentrationTolerance)
    {
        if (permitInitialGuessRetry)
        {
            Info<< "    Rejecting initial equilibrium guess: "
                << species[i] << " min(c)=" << minCi << " mol/m3" << nl;
            transportGuessRejected = true;
            break; // Caller restores all species and reduces the lambda guess.
        }
        // Preserve the failure state before doing any additional operator
        // evaluation; a diagnostic failure must not prevent the snapshot.
        // Only normal AUTO_WRITE fields are emitted.
        currentMgr.writeFailureSnapshot(mesh);

        // This is a post-solve, signed finite-volume operator budget evaluated
        // at the failed concentration. Source terms are those frozen for the
        // failed solve; reaction rates are NOT recomputed from negative ci.
        // Equation relaxation, fvOptions constraints and solver errors can
        // appear in numerical closure. This is NOT a causal decomposition of
        // the change between Picard iterates.
        tmp<volScalarField> tTransient = fvc::ddt(ci);
        tmp<volScalarField> tAdvection = fvc::div(phi, ci);
        tmp<volScalarField> tDiffusion = fvc::laplacian(Di, ci);
        const fvScalarMatrix& optionsMatrix = tOptions();

        // Globally unique owner of the internal-cell minimum. Other ranks
        // contribute zeros but participate in exactly the same reductions.
        label ownerRank = Pstream::nProcs();
        label ownerCell = -1;
        forAll(ci.primitiveField(), celli)
        {
            if (ci[celli] == minCi)
            {
                ownerRank = Pstream::myProcNo();
                ownerCell = celli;
                break;
            }
        }
        reduce(ownerRank, minOp<label>());
        if (ownerRank == Pstream::nProcs())
            FatalErrorInFunction
                << "Could not locate global internal minimum for "
                << species[i] << exit(FatalError);

        scalar before = 0, oldTimeC = 0, after = 0;
        scalar transient = 0, advection = 0, diffusion = 0;
        scalar migration = 0, kinetic = 0, equilibrium = 0;
        scalar optionSource = 0, implicitCorrection = 0, numericalClosure = 0;
        vector cellCentre(vector::zero);
        label globalCell = 0;
        bool optionOffDiagonal = false;
        if (ownerRank == Pstream::myProcNo())
        {
            const label celli = ownerCell;
            before = cBeforeSolve[celli];
            oldTimeC = ci.oldTime()[celli];
            after = ci[celli];
            cellCentre = mesh.C()[celli];
            globalCell = celli;
            transient = tTransient()[celli];
            advection = -tAdvection()[celli];
            diffusion = tDiffusion()[celli];
            migration = tMigrationSource()[celli];
            kinetic = RcKinetic[i][celli];
            equilibrium = RcEquilibrium[i][celli];
            implicitCorrection = tImplicitSink()[celli]
                *(cBeforeSolve[celli] - ci[celli]);
            // Matrix source and diagonal have volume-integrated units.
            // Report the local net source contribution; if an fvOption
            // introduces neighbour coefficients, label this as approximate.
            const scalar V = mesh.V()[celli];
            if (optionsMatrix.source().size() == mesh.nCells())
                optionSource += optionsMatrix.source()[celli]/V;
            // An inactive fvOptions set can return a matrix with no
            // allocated diagonal.  Calling diag() in that case raises
            // OpenFOAM's `diagPtr_ unallocated` fatal error *during the
            // failure diagnosis*, masking the original concentration error.
            if
            (
                optionsMatrix.hasDiag()
             && optionsMatrix.diag().size() == mesh.nCells()
            )
                optionSource -= optionsMatrix.diag()[celli]*ci[celli]/V;
            optionOffDiagonal =
                optionsMatrix.hasUpper() || optionsMatrix.hasLower();
            numericalClosure = transient -
                (advection + diffusion + migration + kinetic
               + equilibrium + implicitCorrection + optionSource);
        }
        reduce(before, sumOp<scalar>());
        reduce(oldTimeC, sumOp<scalar>());
        reduce(after, sumOp<scalar>());
        reduce(cellCentre, sumOp<vector>());
        reduce(globalCell, sumOp<label>());
        reduce(transient, sumOp<scalar>());
        reduce(advection, sumOp<scalar>());
        reduce(diffusion, sumOp<scalar>());
        reduce(migration, sumOp<scalar>());
        reduce(kinetic, sumOp<scalar>());
        reduce(equilibrium, sumOp<scalar>());
        reduce(optionSource, sumOp<scalar>());
        reduce(implicitCorrection, sumOp<scalar>());
        reduce(numericalClosure, sumOp<scalar>());
        reduce(optionOffDiagonal, orOp<bool>());

        // Convert every signed operator rate to a per-timestep concentration
        // contribution. The diagnostic remains a post-solve discrete balance,
        // not a source-by-source attribution of the Picard sweep change.
        const scalar stepSize = runTime.deltaTValue();
        Info<< nl
            << "  failing species: " << species[i] << nl
            << "  min(c)=" << minCi << " mol/m3" << nl
            << "  time=" << runTime.timeName()
            << " s, Picard=" << testedPicardStates
            << ", owner rank=" << ownerRank << nl
            << "  owner local cell=" << globalCell
            << ", centre=" << cellCentre << nl
            << "  Concentrations [mol/m3]:" << nl
            << "    old physical time=" << oldTimeC << nl
            << "    before species solve=" << before << nl
            << "    after species solve=" << after << nl
            << "    delta physical time=" << after-oldTimeC << nl
            << "    delta Picard sweep=" << after-before << nl
            << "    negative tolerance=" << negativeConcentrationTolerance << nl
            << "  Discrete operator balance [mol/m3]:" << nl
            << "    Transient (LHS)=" << transient*stepSize << nl
            << "    Advection (-div)=" << advection*stepSize << nl
            << "    Diffusion (+laplacian)=" << diffusion*stepSize << nl
            << "    Migration (frozen)=" << migration*stepSize << nl
            << "    Kinetic reactions (total, frozen)=" << kinetic*stepSize << nl;
        reactionMgr.reportFailureReactionContributions
        (
            i, ownerRank, ownerCell, equilibrium*stepSize, stepSize
        );
        Info<< "    Semi-implicit kinetic correction="
            << implicitCorrection*stepSize << nl
            << "    fvOptions (assembled local estimate)="
            << optionSource*stepSize << nl
            << "    Numerical closure (LHS - RHS)="
            << numericalClosure*stepSize << nl;
        if (optionOffDiagonal)
            Info<< "    NOTE: fvOptions has off-diagonal entries; local"
                << " option estimate is incomplete." << nl;
        Info<< "  Last Picard corrections (applied before this sweep):" << nl;
        currentMgr.reportCorrectionHistory();
        potentialMgr.reportCorrectionHistory();
        reactionMgr.reportCorrectionHistory();
        reactionMgr.reportFailureSourceCancellation(i, ownerRank, ownerCell);

        FatalErrorInFunction
            << "Negative concentration after transport for "
            << species[i] << ": min(c)=" << minCi << " mol/m3" << nl
            << "negativeConcentrationTolerance="
            << negativeConcentrationTolerance << " mol/m3" << nl
            << "The undershoot exceeds the permitted numerical tolerance."
            << exit(FatalError);
    }

    if (minCi < 0.0)
    {
        Info<< "Clipping numerical concentration undershoot for "
            << species[i]
            << ": min(c)=" << minCi << " mol/m3"
            << " -> 0"
            << nl;

        c[i].max(0.0);
    }
}

// No fast-equilibrium concentration projection is permitted here.
// lambda corrections are calculated by reactionManager after this complete
// transported state has been evaluated, and affect concentrations only through
// the next cEqn solve.

