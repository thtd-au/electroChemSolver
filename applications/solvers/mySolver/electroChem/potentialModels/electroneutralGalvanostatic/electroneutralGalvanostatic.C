#include "electroneutralGalvanostatic.H"
#include "addToRunTimeSelectionTable.H"
#include "fixedGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "fvc.H"
#include "fvcGrad.H"
#include "fvcDiv.H"
#include "fvcLaplacian.H"
#include "fvmLaplacian.H"
#include "PstreamReduceOps.H"
#include "OSspecific.H"
#include <chrono>
#include <fstream>
#include <iomanip>

namespace Foam
{

defineTypeNameAndDebug(electroneutralGalvanostatic, 0);
addToRunTimeSelectionTable
(
    potentialModel,
    electroneutralGalvanostatic,
    dictionary
);

electroneutralGalvanostatic::electroneutralGalvanostatic
(
    fvMesh& mesh,
    const dictionary& electroChemistry,
    const dictionary& reactions,
    const wordList& species,
    PtrList<volScalarField>& c,
    volScalarField& phiE,
    const dimensionedScalar& T,
    const dimensionedScalar& Rgas,
    const dimensionedScalar& F
)
:
    potentialModel(mesh, electroChemistry, reactions, species, c, phiE, T, Rgas, F),
    potentialDict_(electroChemistry.subDict("potential")),
    referencePotential_(potentialDict_.get<scalar>("referencePotential")),
    referencePatchName_(potentialDict_.get<word>("referencePatch")),
    referencePatchID_(mesh.boundaryMesh().findPatchID(referencePatchName_)),
    referenceCell_(-1),
    minConductivity_(potentialDict_.getOrDefault<scalar>("minConductivity", SMALL)),
    absTol_(0.0),
    relTol_(0.0),
    relaxation_(1.0),
    potentialCorrectionInitialGuess_("zero"),
    z_(species.size(), 0.0),
    D_(species.size(), 0.0),
    chargeResidual_(mesh.nCells(), 0.0),
    chargeScale_(mesh.nCells(), 0.0),
    evaluated_(false),
    converged_(false),
    kappa_
    (
        IOobject("kappaModelInternal", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh,
        dimensionedScalar("zero", dimensionSet(-1,-3,3,0,0,2,0), 0.0)
    ),
    jDiff_
    (
        IOobject("jDiffModelInternal", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh,
        dimensionedVector("zero", dimensionSet(0,-2,0,0,0,1,0), vector::zero)
    ),
    kappaFace_(nullptr),
    jDiffFlux_(nullptr),
    deltaPhiCorrection_(nullptr),
    hasFixedPotentialCorrection_(false),
    profilingLog_([&]()
    {
        const word mode = mesh.time().controlDict()
            .optionalSubDict("profiling").getOrDefault<word>("log", "false");
        return mode == "full" || mode == "true";
    }()),
    lastCorrectionTimeIndex_(-1), lastMaxDeltaPhi_(0),
    lastLinearIterations_(0)
{
    if (minConductivity_ <= 0.0)
    {
        FatalIOErrorInFunction(potentialDict_)
            << "minConductivity must be positive"
            << exit(FatalIOError);
    }
    if (referencePatchID_ < 0)
    {
        FatalIOErrorInFunction(potentialDict_)
            << "Unknown referencePatch " << referencePatchName_
            << exit(FatalIOError);
    }

    const dictionary& picard = mesh.solutionDict().subDict("Picard");
    const dictionary& en = picard.subDict("electroneutrality");
    absTol_ = en.get<scalar>("absTol");
    relTol_ = en.get<scalar>("relTol");
    relaxation_ = en.get<scalar>("relaxation");
    potentialCorrectionInitialGuess_ =
        en.getOrDefault<word>("potentialCorrectionInitialGuess", "zero");
    if
    (
        potentialCorrectionInitialGuess_ != "zero"
     && potentialCorrectionInitialGuess_ != "previous"
    )
    {
        FatalIOErrorInFunction(en)
            << "potentialCorrectionInitialGuess must be zero or previous, got "
            << potentialCorrectionInitialGuess_
            << exit(FatalIOError);
    }

    if (absTol_ <= 0 || relTol_ < 0 || relaxation_ <= 0 || relaxation_ > 1)
    {
        FatalIOErrorInFunction(en)
            << "Require absTol>0, relTol>=0 and 0<relaxation<=1"
            << exit(FatalIOError);
    }

    const dictionary& dDict = reactions.subDict("diffusivity");
    const bool hasZ = reactions.found("chargeNumber");
    const dictionary* zDict = hasZ ? &reactions.subDict("chargeNumber") : nullptr;

    forAll(species_, i)
    {
        D_[i] = dDict.get<scalar>(species_[i]);
        if (D_[i] <= 0)
        {
            FatalIOErrorInFunction(dDict)
                << "diffusivity for " << species_[i] << " must be positive"
                << exit(FatalIOError);
        }
        z_[i] = zDict ? zDict->getOrDefault<scalar>(species_[i], 0.0) : 0.0;
    }

    selectReferenceCell();

    // Register the face fields required by galvanostaticPotentialFlux, but do
    // not evaluate the coupled electrode BC during construction.  The first
    // species transport uses the gradient already stored in phiE (phi^(1)).
    // After transport, correct() refreshes kappa/jDiff and deliberately updates
    // the absolute potential BC for the following Picard state.
    kappaFace_.reset
    (
        new surfaceScalarField
        (
            IOobject
            (
                "kappaFace",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            fvc::interpolate(kappa_)
        )
    );

    jDiffFlux_.reset
    (
        new surfaceScalarField
        (
            IOobject
            (
                "jDiffFlux",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            (fvc::interpolate(jDiff_) & mesh.Sf())
        )
    );

    // Preserve the supplied phiE field as the first Picard state.  Only apply
    // a constant gauge shift, which leaves all electric-field gradients
    // unchanged, so the selected reference cell matches referencePotential.
    bool hasFixedPotential = false;
    forAll(phiE_.boundaryField(), patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(phiE_.boundaryField()[patchi]))
        {
            hasFixedPotential = true;
        }
    }
    reduce(hasFixedPotential, orOp<bool>());
    if (!hasFixedPotential)
    {
        const scalar gaugeShift = referencePotential_
            - electroChemParallel::referenceValue(phiE_, referenceCell_);
        phiE_.primitiveFieldRef() += gaugeShift;
        forAll(phiE_.boundaryField(), patchi)
        {
            phiE_.boundaryFieldRef()[patchi] += gaugeShift;
        }
    }
    else
    {
        Info<< "Fixed-potential boundary detected; initial gauge shift disabled" << nl;
    }

}

void electroneutralGalvanostatic::selectReferenceCell()
{
    referenceCell_ =
        electroChemParallel::referenceCell(mesh_, referencePatchName_);
}

void electroneutralGalvanostatic::updateCurrentFields(const bool includeVectorDiagnostic)
{
    kappa_ = dimensionedScalar("zero", kappa_.dimensions(), 0.0);
    if (includeVectorDiagnostic)
        jDiff_ = dimensionedVector("zero", jDiff_.dimensions(), vector::zero);

    forAll(c_, i)
    {
        if (mag(z_[i]) <= SMALL)
        {
            continue;
        }

        const volScalarField& Di =
            mesh_.lookupObject<volScalarField>("D_eff_" + species_[i]);

        // Full-field algebra is intentional here.  This routine is called only
        // after the species transport step, whose electrode BCs have already
        // been evaluated using the frozen phiE gradient from Picard state k.
        // Hence boundary concentrations/gradients now belong to c^(k+1).
        kappa_ +=
            sqr(F_)*sqr(z_[i])*Di*c_[i]
           /(Rgas_*T_);

        if (includeVectorDiagnostic)
            jDiff_ -= F_*z_[i]*Di*fvc::grad(c_[i]);
    }

    kappaFace_() = fvc::interpolate(kappa_);


    // Use species-face diffusion discretization consistent with transport.
    // Accumulate directly into the persistent registered face-flux field.
    // The previous temporary jDiffSpeciesFaces duplicated a full surface
    // scalar field on every current update and was copied back afterwards.
    jDiffFlux_() = dimensionedScalar("zero", jDiffFlux_().dimensions(), 0.0);
    forAll(c_, i)
    {
        if (mag(z_[i]) <= SMALL) continue;
        const volScalarField& Di =
            mesh_.lookupObject<volScalarField>("D_eff_" + species_[i]);
        jDiffFlux_() -=
            F_*z_[i]*fvc::interpolate(Di)*fvc::snGrad(c_[i])*mesh_.magSf();
    }

}

void electroneutralGalvanostatic::evaluateConstraint()
{
    evaluated_ = true;
    converged_ = true;

    forAll(chargeResidual_, celli)
    {
        scalar E = 0.0;
        scalar ionic = 0.0;
        forAll(c_, i)
        {
            const scalar ci = c_[i][celli];
            E += z_[i]*ci;
            ionic += mag(z_[i])*ci;
        }

        chargeResidual_[celli] = E;
        chargeScale_[celli] = max(ionic, absTol_);

        const scalar allowed = max(absTol_, relTol_*chargeScale_[celli]);

        if (!(mag(E) <= allowed))
        {
            converged_ = false;
        }
    }

    reduce(converged_, andOp<bool>());
}

bool electroneutralGalvanostatic::converged() const
{
    if (!evaluated_)
    {
        FatalErrorInFunction
            << "electroneutrality requested before evaluateConstraint()"
            << exit(FatalError);
    }
    return converged_;
}

void electroneutralGalvanostatic::setCorrectionBoundaryConditions
(
    volScalarField& deltaPhi
) const
{
    forAll(deltaPhi.boundaryField(), patchi)
    {
        fvPatchScalarField& dp = deltaPhi.boundaryFieldRef()[patchi];
        const fvPatchScalarField& p = phiE_.boundaryField()[patchi];

        if (electroChemParallel::preserveConstraint(p))
        {
            // The distributed solve and geometric BCs handle these patches.
            continue;
        }

        if (isA<fixedValueFvPatchScalarField>(p))
        {
            fixedValueFvPatchScalarField& dpv =
                refCast<fixedValueFvPatchScalarField>(dp);
            // The absolute potential boundary is already prescribed.
            // Its correction must vanish at the reservoir.
            dpv == scalar(0);
        }
        else
        {
            fixedGradientFvPatchScalarField& dpg =
                refCast<fixedGradientFvPatchScalarField>(dp);
            if (isA<fixedGradientFvPatchScalarField>(p))
            {
                const fixedGradientFvPatchScalarField& pg =
                    refCast<const fixedGradientFvPatchScalarField>(p);
                dpg.gradient() = pg.gradient() - p.snGrad();
            }
            else
            {
                dpg.gradient() = 0.0;
            }
        }
    }
}

void electroneutralGalvanostatic::correct(const bool force)
{
    if (!evaluated_)
    {
        FatalErrorInFunction
            << "correct() requires a transported state evaluated first"
            << exit(FatalError);
    }
    // BV boundary-current consistency may require another current-conservation
    // solve even when the deliberately relaxed neutrality test already passes.
    if (converged_ && !force) return;

    // Subsection profile. Each phase is measured locally, then reduced as a
    // rank-wise maximum before buffered output (only when profiling is enabled).
    using Clock = std::chrono::steady_clock;
    const bool prof = profilingLog_;
    scalar timings[7] = {0,0,0,0,0,0,0};
    const auto tick = []() { return Clock::now(); };
    const auto secs = [](const Clock::time_point& t)
    {
        return std::chrono::duration_cast<std::chrono::duration<scalar>>(Clock::now()-t).count();
    };
    const auto tFields = tick();
    updateCurrentFields();
    timings[0] = secs(tFields);

    // Update the absolute phiE galvanostatic gradients now that jDiffFlux and
    // kappaFace correspond to the current transported concentrations.
    const auto tBC = tick();
    phiE_.boundaryFieldRef().evaluate();
    timings[1] = secs(tBC);

    const auto tPrepare = tick();
    if (!deltaPhiCorrection_.valid())
    {
        wordList correctionPatchTypes(mesh_.boundary().size(), "fixedGradient");
        forAll(phiE_.boundaryField(), patchi)
        {
            const fvPatchScalarField& p = phiE_.boundaryField()[patchi];
            if (electroChemParallel::preserveConstraint(p))
                correctionPatchTypes[patchi] = electroChemParallel::constraintType(p);
            else if (isA<fixedValueFvPatchScalarField>(p))
            {
                correctionPatchTypes[patchi] = "fixedValue";
                hasFixedPotentialCorrection_ = true;
            }
        }
        reduce(hasFixedPotentialCorrection_, orOp<bool>());
        deltaPhiCorrection_.reset
        (
            new volScalarField
            (
                IOobject("deltaPhiE", mesh_.time().timeName(), mesh_,
                    IOobject::NO_READ, IOobject::NO_WRITE, false),
                mesh_, dimensionedScalar("zero", phiE_.dimensions(), 0.0),
                correctionPatchTypes
            )
        );
    }
    volScalarField& deltaPhi = deltaPhiCorrection_();
    // Optionally use the preceding *solved correction* as the initial guess.
    // The first correction always starts from zero.  The equation, updated
    // boundary gradients, reference constraint, and Picard coupling are
    // otherwise identical to the original implementation.
    if (potentialCorrectionInitialGuess_ == "zero")
    {
        deltaPhi.primitiveFieldRef() = scalar(0);
    }
    timings[2] = secs(tPrepare);

    const auto tCorrectionBC = tick();
    setCorrectionBoundaryConditions(deltaPhi);
    deltaPhi.correctBoundaryConditions();
    timings[3] = secs(tCorrectionBC);

    const label outputLevel = picardOutputLevel(mesh_.time().controlDict());
    // Correct the frozen-concentration current-conservation residual.
    // j = jDiff - kappa*grad(phiE), so the updated field targets div(j)=0.
    const auto tAssembly = tick();
    fvScalarMatrix deltaEqn
    (
        fvm::laplacian(kappa_, deltaPhi)
      == fvc::div(jDiffFlux_()) - fvc::laplacian(kappa_, phiE_)
    );
    if (!hasFixedPotentialCorrection_) deltaEqn.setReference(referenceCell_, 0.0);
    timings[4] = secs(tAssembly);
    dictionary solverControls(deltaEqn.solverDict(phiE_.name()));
    // Emit the result explicitly so the selected Picard verbosity does not
    // depend on the linear solver's own logging implementation.
    solverControls.set("log", label(0));
    const auto tSolve = tick();
    const auto potentialPerformance = deltaEqn.solve(solverControls);
    timings[5] = secs(tSolve);
    lastCorrectionTimeIndex_ = mesh_.time().timeIndex();
    lastLinearIterations_ = potentialPerformance.nIterations();
    const scalar maxAbsDeltaPhi = gMax(mag(deltaPhi.primitiveField()));
    lastMaxDeltaPhi_ = relaxation_*maxAbsDeltaPhi;
    if (outputLevel >= 1)
    {
        Info<< "    potential solve " << solverControls.get<word>("solver")
            << ": " << potentialPerformance.nIterations() << " iterations";
        if (outputLevel >= 2)
            Info<< ", initial=" << potentialPerformance.initialResidual()
                << ", final=" << potentialPerformance.finalResidual()
                << ", converged=" << potentialPerformance.converged();
        Info<< nl;
    }
    if (outputLevel >= 2)
        Info<< "    max|deltaPhiE|=" << maxAbsDeltaPhi << " V"
            << ", relaxation=" << relaxation_
            << ", applied=" << lastMaxDeltaPhi_ << " V" << nl;

    const auto tUpdate = tick();
    phiE_.primitiveFieldRef() += relaxation_*deltaPhi.primitiveField();
    phiE_.correctBoundaryConditions();
    timings[6] = secs(tUpdate);

    if (prof)
    {
        for (scalar& value : timings) reduce(value, maxOp<scalar>());
        if (Pstream::master())
        {
            // Buffered stream avoids reopening/flushing a file on every solve.
            static std::ofstream log;
            if (!log.is_open())
            {
                const fileName dir = mesh_.time().globalPath()/"postProcessing"/"profiling";
                mkDir(dir);
                log.open((dir/"potential_detail.dat").c_str(), std::ios::app);
                if (!log) FatalErrorInFunction << "Cannot open potential_detail.dat" << exit(FatalError);
                log << "# time fields_s absoluteBC_s reuseField_s correctionBC_s assembly_s solve_s update_s linearIterations initialResidual finalResidual\n";
            }
            log << std::setprecision(12) << mesh_.time().value();
            for (const scalar value : timings) log << " " << value;
            log << " " << potentialPerformance.nIterations()
                << " " << potentialPerformance.initialResidual()
                << " " << potentialPerformance.finalResidual() << "\n";
        }
    }

    evaluated_ = false; // correction must be followed by transport before retest
}

void electroneutralGalvanostatic::report() const
{
    const label level = picardOutputLevel(mesh_.time().controlDict());
    if (level < 0) return;
    scalar maxAbs = 0.0, maxRel = 0.0;
    forAll(chargeResidual_, celli)
    {
        maxAbs = max(maxAbs, mag(chargeResidual_[celli]));
        maxRel = max(maxRel,
            mag(chargeResidual_[celli])/chargeScale_[celli]);
    }
    reduce(maxAbs, maxOp<scalar>());
    reduce(maxRel, maxOp<scalar>());
    Info<< "    EN: " << (evaluated_ && converged_ ? "PASS" : "FAIL") << nl
        << "    max|E|=" << maxAbs << " mol/m3, maxRel=" << maxRel;
    if (!converged_) Info<< ", configured relaxation=" << relaxation_;
    Info<< nl;
    if (level >= 2)
        Info<< "    tolerances: abs=" << absTol_ << ", rel=" << relTol_ << nl;
}

void electroneutralGalvanostatic::reportCorrectionHistory() const
{
    if (lastCorrectionTimeIndex_ != mesh_.time().timeIndex())
    {
        Info<< "  Last potential correction: none this timestep" << nl;
        return;
    }
    Info<< "  Last potential correction: relaxation=" << relaxation_
        << ", applied max|deltaPhiE|=" << lastMaxDeltaPhi_
        << " V, linear iterations=" << lastLinearIterations_ << nl;
}

} // End namespace Foam

