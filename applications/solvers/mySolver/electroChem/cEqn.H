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

    fvScalarMatrix ciEqn
    (
        fvm::ddt(ci)
      + fvm::div(phi, ci)
     ==
        fvm::laplacian(Di, ci)
      + tMigrationSource()
      + tReactionSource()
      + fvOptions(ci)
    );

    ciEqn.relax();
    fvOptions.constrain(ciEqn);

    // S_i = V/aP_i must come from the final constrained transport matrix.
    reactionMgr.setTransportResponse(i, ciEqn);

    dictionary transportControls(ciEqn.solverDict(ci.name()));
    transportControls.set("log", reactionMgr.transportLogLevel());
    const auto transportPerformance = ciEqn.solve(transportControls);
    if (reactionMgr.equilibriumDiagnostics())
    {
        Pout<< "EQDIAG linearSolve species=" << species[i]
            << " initialResidual=" << transportPerformance.initialResidual()
            << " finalResidual=" << transportPerformance.finalResidual()
            << " iterations=" << transportPerformance.nIterations()
            << " converged=" << transportPerformance.converged() << nl;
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

    const scalar minCi = gMin(c[i]);

    if (minCi < -negativeConcentrationTolerance)
    {
        if (permitInitialGuessRetry)
        {
            Info<< "    Rejecting initial equilibrium guess: "
                << species[i] << " min(c)=" << minCi << " mol/m3" << nl;
            transportGuessRejected = true;
            break; // Caller restores all species and reduces the lambda guess.
        }
        // Diagnose the first rejected species without modifying any field.
        // V/aP diagonal scaling is a useful *local estimate*, not an exact
        // decomposition: advection, diffusion, boundary coupling, fvOptions
        // and off-diagonal effects all enter the remainder.
        volScalarField deltaKinetic
        (
            IOobject("failure_dC_kinetic_" + species[i], runTime.timeName(),
                mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh, dimensionedScalar("zero", ci.dimensions(), 0.0)
        );
        volScalarField deltaEquilibrium
        (
            IOobject("failure_dC_equilibrium_" + species[i], runTime.timeName(),
                mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh, dimensionedScalar("zero", ci.dimensions(), 0.0)
        );
        volScalarField deltaMigration
        (
            IOobject("failure_dC_migration_" + species[i], runTime.timeName(),
                mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh, dimensionedScalar("zero", ci.dimensions(), 0.0)
        );
        volScalarField deltaRemainder
        (
            IOobject("failure_dC_remainder_" + species[i], runTime.timeName(),
                mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh, dimensionedScalar("zero", ci.dimensions(), 0.0)
        );
        const scalarField& migr = tMigrationSource().primitiveField();
        const scalarField& diag = ciEqn.diag();
        forAll(ci.primitiveField(), celli)
        {
            const scalar response = std::isfinite(diag[celli])
                && mag(diag[celli]) > VSMALL
                ? mesh.V()[celli]/diag[celli] : scalar(0);
            deltaKinetic[celli] = response*RcKinetic[i][celli];
            deltaEquilibrium[celli] = response*RcEquilibrium[i][celli];
            deltaMigration[celli] = response*migr[celli];
            deltaRemainder[celli] = ci[celli] - cBeforeSolve[celli]
                - deltaKinetic[celli] - deltaEquilibrium[celli]
                - deltaMigration[celli];
        }

        // Collective owner selection: output one diagnostic for the actual
        // global minimum, not unrelated per-processor cell minima.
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
        scalar before = 0.0, kinetic = 0.0, equilibrium = 0.0;
        scalar migration = 0.0, remainder = 0.0;
        if (ownerRank == Pstream::myProcNo() && ownerCell >= 0)
        {
            before = cBeforeSolve[ownerCell];
            kinetic = deltaKinetic[ownerCell];
            equilibrium = deltaEquilibrium[ownerCell];
            migration = deltaMigration[ownerCell];
            remainder = deltaRemainder[ownerCell];
        }
        reduce(before, sumOp<scalar>());
        reduce(kinetic, sumOp<scalar>());
        reduce(equilibrium, sumOp<scalar>());
        reduce(migration, sumOp<scalar>());
        reduce(remainder, sumOp<scalar>());
        const scalar strongest = min(min(kinetic, equilibrium), migration);
        const word suspected = strongest >= 0 ? word("noNegativeExplicitTerm")
            : kinetic <= equilibrium && kinetic <= migration
            ? word("kinetics") : equilibrium <= migration
            ? word("equilibrium") : word("migration");
        Info<< "Negative-overshoot diagnosis for " << species[i]
            << " at time " << runTime.timeName() << nl
            << "    global min(c)=" << minCi << " mol/m3"
            << ", owner rank=" << ownerRank << nl
            << "    c before this species solve=" << before << " mol/m3" << nl
            << "    local diagonal-scaled contributions [mol/m3]:"
            << " kinetic=" << kinetic << ", equilibrium=" << equilibrium
            << ", migration=" << migration
            << ", remainder=" << remainder << nl
            << "    strongest negative explicit term: " << suspected << nl
            << "    Approximate decomposition only (V/aP); remainder includes"
            << " advection, diffusion, off-diagonals, BCs and fvOptions." << nl;
        // These four extra volume fields allow spatial inspection in ParaView.
        deltaKinetic.write();
        deltaEquilibrium.write();
        deltaMigration.write();
        deltaRemainder.write();
        // Write every available registered field, including NO_WRITE fields.
        // On this path other species may still be from the previous sweep.
        currentMgr.writeFailureSnapshot(mesh, "negativeConcentration");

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

