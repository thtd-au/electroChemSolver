#include "ButlerVolmer.H"
#include "potentialManager.H"
#include "addToRunTimeSelectionTable.H"
#include "IOdictionary.H"
#include "OStringStream.H"
#include "IStringStream.H"
#include "PstreamReduceOps.H"
#include "token.H"
#include "OSspecific.H"
#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <limits>
#include <fstream>
#include <iomanip>

namespace Foam
{
namespace
{
// Numerical helpers are private to this translation unit.
namespace electroChemBV
{

template<class Real> struct Evaluation
{
    Real residual;
    Real derivative;
    Real logScale;
};

// Integrated BV current is exp(logA+a*x)-exp(logC-c*x).
// Scale all terms together before exponentiation to avoid overflow while
// bracketing. residual/derivative is still the unscaled Newton step.
template<class Real>
Evaluation<Real> evaluate
(
    Real logA, Real logC, Real a, Real c, Real x, Real target
)
{
    const Real positive = logA + a*x;
    const Real negative = logC - c*x;
    const Real logTarget = target == Real(0)
        ? -std::numeric_limits<Real>::infinity() : std::log(std::abs(target));
    const Real scale = std::max(std::max(positive, negative), logTarget);
    const Real ep = std::exp(positive - scale);
    const Real en = std::exp(negative - scale);
    const Real et = target == Real(0) ? Real(0)
        : std::copysign(std::exp(logTarget - scale), target);
    return {ep-en-et, a*ep+c*en, scale};
}

template<class Real> struct Root
{
    Real x;
    int iterations;
};

template<class Real>
Root<Real> solve
(
    Real logA, Real logC, Real a, Real c, Real target,
    Real currentTolerance, Real initial, Real initialSpan, int maxIterations
)
{
    const Real negInf = -std::numeric_limits<Real>::infinity();
    if ((!std::isfinite(logA) && logA != negInf)
     || (!std::isfinite(logC) && logC != negInf))
        throw std::runtime_error("Invalid integrated BV coefficients");
    if (logA == negInf && logC == negInf)
    {
        if (target == Real(0)) return {initial,0};
        throw std::runtime_error("Both BV branches are depleted: target current is infeasible");
    }
    if (logA == negInf || logC == negInf)
    {
        if ((logA == negInf && target >= Real(0))
         || (logC == negInf && target <= Real(0)))
            throw std::runtime_error("Target current has no finite root with the remaining BV branch");
        const Real x = logC == negInf
            ? (std::log(target)-logA)/a
            : (logC-std::log(-target))/c;
        if (!std::isfinite(x)) throw std::runtime_error("Non-finite single-branch BV root");
        return {x,1};
    }
    Real span = initialSpan;
    Real lo = initial-span, hi = initial+span;
    int expanded = 0;
    while
    (
        evaluate(logA,logC,a,c,lo,target).residual > Real(0)
     || evaluate(logA,logC,a,c,hi,target).residual < Real(0)
    )
    {
        if (++expanded >= maxIterations)
            throw std::runtime_error("Could not bracket the electrode potential");
        span *= Real(2);
        lo = initial-span;
        hi = initial+span;
        if (!std::isfinite(lo) || !std::isfinite(hi))
            throw std::runtime_error("Non-finite electrode-potential bracket");
    }

    Real x = initial;
    Real lastStep = hi-lo;
    Real previousStep = lastStep;
    for (int iter=0; iter<maxIterations; ++iter)
    {
        const auto e = evaluate(logA,logC,a,c,x,target);
        const Real scaledTolerance = std::exp(std::log(currentTolerance)-e.logScale);
        if (std::abs(e.residual) <= scaledTolerance) return {x,iter+1};
        if (e.residual > Real(0)) hi=x;
        else lo=x;
        const Real newtonStep = e.derivative > Real(0)
            ? e.residual/e.derivative : std::numeric_limits<Real>::infinity();
        Real next = x-newtonStep;
        // Accept Newton while it stays in the bracket and makes sufficient
        // step-size progress. Otherwise bisect. Unlike periodic bisection,
        // this preserves rapid local Newton convergence (rtsafe criterion).
        if
        (
            !std::isfinite(next) || next<=lo || next>=hi
         || std::abs(newtonStep) > Real(0.5)*std::abs(previousStep)
        ) next = lo+(hi-lo)/Real(2);
        previousStep = lastStep;
        lastStep = next-x;
        x=next;
    }
    throw std::runtime_error("Electrode-potential root did not converge");
}

template<class Real>
Real localCurrent(Real i0, Real a, Real c, Real eta)
{
    const Real largest = std::max(a*eta, -c*eta);
    const Real limit = std::log(std::numeric_limits<Real>::max())-Real(4);
    if (!std::isfinite(eta) || largest+std::log(i0)>limit)
        throw std::runtime_error("Local BV exponential exceeds the scalar range");
    // expm1 retains precision close to equilibrium; both branches vanish
    // together at eta=0. No clipping of the physical current is performed.
    if (largest < Real(50))
        return i0*(std::expm1(a*eta)-std::expm1(-c*eta));
    return std::exp(std::log(i0)+a*eta)-std::exp(std::log(i0)-c*eta);
}

// Exact branch extinction is represented by log(C)=-infinity, without a floor.
template<class Real>
Real weightedCurrent(Real i0, Real a, Real c, Real etaRef, Real logCa, Real logCc)
{
    if (logCa == Real(0) && logCc == Real(0))
        return localCurrent(i0,a,c,etaRef);
    if (!std::isfinite(etaRef)) throw std::runtime_error("Non-finite reference overpotential");
    const Real lp=std::log(i0)+logCa+a*etaRef;
    const Real ln=std::log(i0)+logCc-c*etaRef;
    const Real negInf=-std::numeric_limits<Real>::infinity();
    if (lp == negInf && ln == negInf) return Real(0);
    if (std::max(lp,ln)>std::log(std::numeric_limits<Real>::max())-Real(4))
        throw std::runtime_error("Concentration-dependent BV current exceeds scalar range");
    if (lp>=ln) return std::exp(lp)*(-std::expm1(ln-lp));
    return std::exp(ln)*std::expm1(lp-ln);
}

// Statistics use the area-weighted inner product over both electrodes.
template<class Real>
Real aitkenFactor
(
    Real omega, Real initial, Real lower, bool history,
    Real numerator, Real denominator, Real oldNorm, Real newNorm
)
{
    if (!history) return initial;
    if (newNorm > Real(4)*oldNorm) return std::max(lower, Real(0.5)*omega);
    if
    (
        denominator > Real(100)*std::numeric_limits<Real>::epsilon()
            *std::max(oldNorm, newNorm)
    )
    {
        const Real proposed = -omega*numerator/denominator;
        return std::isfinite(proposed) && proposed > Real(0)
            ? std::max(lower, std::min(Real(1), proposed))
            : std::max(lower, Real(0.5)*omega);
    }
    return omega;
}

template<class Real> struct VoltageBudget
{
    Real cell, equilibrium, activation, electrolyte, excess, closure;
};

template<class Real>
VoltageBudget<Real> voltageBudget
(
    Real phiSa, Real phiSc, Real Eqa, Real Eqc,
    Real etaMeanA, Real etaMeanC, Real phiEMeanA, Real phiEMeanC
)
{
    const Real cell = phiSa-phiSc;
    const Real equilibrium = Eqa-Eqc;
    const Real activation = etaMeanA-etaMeanC;
    const Real electrolyte = phiEMeanA-phiEMeanC;
    return {cell, equilibrium, activation, electrolyte, cell-equilibrium,
        cell-equilibrium-activation-electrolyte};
}

} // namespace electroChemBV

scalar electronCoefficient(const fvPatchScalarField& patchField)
{
    OStringStream output;
    output << token::BEGIN_BLOCK << nl;
    patchField.write(output);
    output << token::END_BLOCK << nl;
    IStringStream input(output.str());
    const dictionary dict(input);
    return dict.get<scalar>("electronStoichCoeff");
}

bool finitePositive(const scalar value)
{
    return std::isfinite(value) && value > 0;
}
}

defineTypeNameAndDebug(ButlerVolmer, 0);
addToRunTimeSelectionTable(currentModel, ButlerVolmer, dictionary);

ButlerVolmer::ButlerVolmer
(
    fvMesh& mesh, const dictionary& currentDict, const volScalarField& phiE
)
:
    ButlerVolmer(mesh, currentDict, phiE, true, false)
{}

ButlerVolmer::ButlerVolmer
(
    fvMesh& mesh, const dictionary& currentDict, const volScalarField& phiE,
    const bool initialise, const bool referenceState
)
:
    currentModel(mesh, currentDict, phiE),
    appliedCurrentDensity_(currentDict.get<scalar>("appliedCurrentDensity")),
    referencePatchName_(currentDict.get<word>("currentDensityReferencePatch")),
    electrodeNames_(currentDict.subDict("electrodes").sortedToc()),
    patchIDs_(electrodeNames_.size(), -1),
    nuE_(electrodeNames_.size(), 0),
    i0_(electrodeNames_.size(), 0),
    alphaA_(electrodeNames_.size(), 0),
    alphaC_(electrodeNames_.size(), 0),
    Ebase_(electrodeNames_.size(), 0),
    phiS_(electrodeNames_.size(), 0),
    targetCurrent_(electrodeNames_.size(), 0),
    area_(electrodeNames_.size(), 0),
    actualCurrent_(electrodeNames_.size(), 0),
    bvResidual_(electrodeNames_.size(), 0),
    boundaryResidual_(electrodeNames_.size(), 0),
    rootIterations_(electrodeNames_.size(), 0),
    currentChange_(electrodeNames_.size(), 0),
    appliedCurrentChange_(electrodeNames_.size(), 0),
    metalPotentialChange_(electrodeNames_.size(), 0),
    T_(0), F_(0), R_(8.31446261815324),
    referenceState_(referenceState),
    absTol_(0), relTol_(0), rootAbsTol_(0), rootRelTol_(0),
    rootMaxIter_(100), currentRelaxation_(1),
    relaxationMethod_("fixed"),
    relaxationMin_(0.005), activeRelaxation_(1),
    previousResidual_(electrodeNames_.size()),
    relaxationTimeIndex_(-1), haveResidual_(false),
    initialized_(false), evaluated_(false), converged_(false)
{
    const IOdictionary& ec = mesh.lookupObject<IOdictionary>("electroChemistry");
    if (ec.subDict("potential").get<word>("model") == "none")
    {
        FatalIOErrorInFunction(currentDict_)
            << "ButlerVolmer requires an active electrolyte potential model. "
            << "Use constantCurrent for potential-isolation tests."
            << exit(FatalIOError);
    }
    T_ = ec.get<scalar>("temperature");
    F_ = ec.get<scalar>("FaradayConstant");
    const dictionary& controls = mesh.solutionDict().subDict("Picard").subDict("current");
    absTol_ = controls.get<scalar>("absTol");
    relTol_ = controls.get<scalar>("relTol");
    rootAbsTol_ = controls.getOrDefault<scalar>("rootAbsTol", 1e-10);
    rootRelTol_ = controls.getOrDefault<scalar>("rootRelTol", 1e-10);
    rootMaxIter_ = controls.getOrDefault<label>("rootMaxIter", 100);
    currentRelaxation_ = controls.getOrDefault<scalar>("relaxation", 1.0);
    relaxationMethod_ = controls.getOrDefault<word>("relaxationMethod", "fixed");
    relaxationMin_ = controls.getOrDefault<scalar>("relaxationMin", 0.005);
    activeRelaxation_ = currentRelaxation_;
    if (controls.found("relaxationMax"))
        FatalIOErrorInFunction(controls)
            << "Remove obsolete current/relaxationMax. Aitken uses "
            << "relaxation as its initial factor, relaxationMin as its "
            << "lower bound, and a fixed upper bound of 1."
            << exit(FatalIOError);
    if (relaxationMethod_ != "fixed" && relaxationMethod_ != "Aitken")
        FatalIOErrorInFunction(controls)
            << "current/relaxationMethod must be fixed or Aitken"
            << exit(FatalIOError);
    if
    (
        relaxationMethod_ == "Aitken"
     && (!finitePositive(relaxationMin_)
      || relaxationMin_ > currentRelaxation_)
    )
        FatalIOErrorInFunction(controls)
            << "Require 0 < relaxationMin <= relaxation <= 1"
            << exit(FatalIOError);
    if (!finitePositive(currentRelaxation_) || currentRelaxation_ > 1)
        FatalIOErrorInFunction(controls)
            << "current/relaxation must be finite and in (0,1]"
            << exit(FatalIOError);

    if
    (
        !std::isfinite(appliedCurrentDensity_) || appliedCurrentDensity_ < 0
     || !finitePositive(T_) || !finitePositive(F_)
     || !finitePositive(absTol_) || !std::isfinite(relTol_) || relTol_ < 0
     || !finitePositive(rootAbsTol_) || !std::isfinite(rootRelTol_) || rootRelTol_ < 0
     || rootMaxIter_ < 1
    )
    {
        FatalIOErrorInFunction(currentDict_)
            << "Invalid BV settings: require finite non-negative appliedCurrentDensity, "
            << "positive T/F/absolute tolerances, non-negative relative tolerances "
            << "and rootMaxIter>=1." << exit(FatalIOError);
    }
    if (electrodeNames_.size() != 2)
    {
        FatalIOErrorInFunction(currentDict_)
            << "This BV implementation requires exactly two electrode patches, "
            << "one anodic and one cathodic." << exit(FatalIOError);
    }

    forAll(electrodeNames_, e)
    {
        const label patchi = mesh.boundaryMesh().findPatchID(electrodeNames_[e]);
        if (patchi < 0)
            FatalIOErrorInFunction(currentDict_) << "Unknown electrode patch "
                << electrodeNames_[e] << exit(FatalIOError);
        patchIDs_[e] = patchi;
        const fvPatchScalarField& p = phiE.boundaryField()[patchi];
        if (p.type() != "galvanostaticPotentialFlux")
            FatalIOErrorInFunction(currentDict_) << "Electrode " << electrodeNames_[e]
                << " requires galvanostaticPotentialFlux on phiE" << exit(FatalIOError);
        nuE_[e] = electronCoefficient(p);
        const dictionary& electrode = currentDict.subDict("electrodes").subDict(electrodeNames_[e]);
        i0_[e] = electrode.get<scalar>("i0");
        alphaA_[e] = electrode.get<scalar>("alpha_a");
        alphaC_[e] = electrode.get<scalar>("alpha_c");
        if (electrode.found(referenceState_ ? "Eeq" : "Eref"))
            FatalIOErrorInFunction(electrode)
                << "Use only " << (referenceState_ ? "Eref" : "Eeq")
                << " for this current model; remove "
                << (referenceState_ ? "Eeq" : "Eref") << exit(FatalIOError);
        if (!referenceState_ && electrode.found("concentrationDependence"))
            FatalIOErrorInFunction(electrode)
                << "concentrationDependence requires concentrationButlerVolmer"
                << exit(FatalIOError);
        // Share the controller, but keep the two input conventions explicit.
        Ebase_[e] = electrode.get<scalar>(referenceState_ ? "Eref" : "Eeq");
        if
        (
            !finitePositive(i0_[e]) || !finitePositive(alphaA_[e])
         || !finitePositive(alphaC_[e]) || !std::isfinite(Ebase_[e])
         || !std::isfinite(nuE_[e]) || mag(nuE_[e]) <= SMALL
        )
            FatalIOErrorInFunction(electrode)
                << "Require finite positive i0/alpha_a/alpha_c, finite "
                << (referenceState_ ? "Eref" : "Eeq") << " "
                << "and non-zero finite electronStoichCoeff" << exit(FatalIOError);
    }
    if ((nuE_[0] > 0) == (nuE_[1] > 0))
        FatalIOErrorInFunction(currentDict_) << "Electrode electron coefficients "
            << "must have opposite signs" << exit(FatalIOError);
    if (electrodeNames_.find(referencePatchName_) < 0)
        FatalIOErrorInFunction(currentDict_) << "currentDensityReferencePatch must "
            << "name one of the configured electrodes" << exit(FatalIOError);
    forAll(phiE.boundaryField(), patchi)
    {
        if
        (
            phiE.boundaryField()[patchi].type() == "galvanostaticPotentialFlux"
         && electrodeNames_.find(mesh.boundary()[patchi].name()) < 0
        )
            FatalIOErrorInFunction(currentDict_) << "Electrode patch "
                << mesh.boundary()[patchi].name() << " lacks a current/electrodes entry"
                << exit(FatalIOError);
    }
    // No kappa or diffusion-current field is needed for this initial root.
    if (initialise) correct();
}

void ButlerVolmer::logConcentrationFactors
(
    const label e, scalarField& logCa, scalarField& logCc
) const
{
    const label n=phiE_.boundaryField()[patchIDs_[e]].size();
    logCa.setSize(n,0); logCc.setSize(n,0);
    logCa=scalar(0); logCc=scalar(0);
}

scalar ButlerVolmer::currentTolerance(const scalar value) const
{
    return max(absTol_, relTol_*max(mag(value), appliedCurrentDensity_));
}

void ButlerVolmer::correct()
{
    const scalarList previousPhiS(phiS_);
    const label refi = mesh_.boundaryMesh().findPatchID(referencePatchName_);
    if (refi < 0) FatalErrorInFunction << "Missing reference electrode patch"
        << exit(FatalError);
    const scalar refArea = gSum(mesh_.magSf().boundaryField()[refi]);
    if (!finitePositive(refArea)) FatalErrorInFunction << "Invalid reference electrode area"
        << exit(FatalError);
    const scalar systemCurrent = appliedCurrentDensity_*refArea;
    if (!std::isfinite(systemCurrent)) FatalErrorInFunction
        << "System current exceeds the scalar range" << exit(FatalError);
    electrodeCurrentDensity_.primitiveFieldRef() = 0.0;
    forAll(electrodeCurrentDensity_.boundaryField(), patchi)
    {
        // Retain the previous electrode distribution for Picard relaxation.
        if (electrodeNames_.find(mesh_.boundary()[patchi].name()) < 0)
            electrodeCurrentDensity_.boundaryFieldRef()[patchi] = 0.0;
    }

    // Use one area-weighted factor over both electrodes: their distributions
    // are coupled through the electrolyte potential. Restart history per step.
    if (relaxationTimeIndex_ != mesh_.time().timeIndex())
    {
        relaxationTimeIndex_ = mesh_.time().timeIndex();
        activeRelaxation_ = currentRelaxation_;
        haveResidual_ = false;
    }
    List<scalarField> baseCurrent(electrodeNames_.size());
    List<scalarField> candidates(electrodeNames_.size());
    List<scalarField> residual(electrodeNames_.size());
    scalarList potentialIncrement(electrodeNames_.size(), 0);
    scalar numerator = 0, denominator = 0, oldNorm = 0, newNorm = 0;
    bool historyValid = haveResidual_;

    forAll(electrodeNames_, e)
    {
        const label patchi = mesh_.boundaryMesh().findPatchID(electrodeNames_[e]);
        if (patchi < 0) FatalErrorInFunction << "Missing electrode "
            << electrodeNames_[e] << exit(FatalError);
        patchIDs_[e] = patchi;
        const scalarField& areas = mesh_.magSf().boundaryField()[patchi];
        const fvPatchScalarField& p = phiE_.boundaryField()[patchi];
        area_[e] = gSum(areas);
        if (!finitePositive(area_[e])) FatalErrorInFunction << "Invalid area on "
            << electrodeNames_[e] << exit(FatalError);

        // Center the root at the area-mean electrolyte potential plus Eeq.
        const scalar phiRef = gSum(areas*scalarField(p))/area_[e] + Ebase_[e];
        const scalar a = alphaA_[e]*F_/(R_*T_);
        const scalar c = alphaC_[e]*F_/(R_*T_);
        scalarField logCa, logCc;
        logConcentrationFactors(e, logCa, logCc);
        scalarField logTermsA(p.size(), 0), logTermsC(p.size(), 0);
        const scalar negInf=-std::numeric_limits<scalar>::infinity();
        scalar maxA=negInf, maxC=negInf;
        forAll(p, f)
        {
            if (!finitePositive(areas[f]) || !std::isfinite(p[f]))
                FatalErrorInFunction << "Invalid area/potential on "
                    << electrodeNames_[e] << " face " << f << exit(FatalError);
            const scalar delta = phiRef-p[f]-Ebase_[e];
            const scalar logWeight = std::log(i0_[e]) + std::log(areas[f]);
            logTermsA[f] = logWeight+logCa[f]+a*delta;
            logTermsC[f] = logWeight+logCc[f]-c*delta;
            maxA = max(maxA, logTermsA[f]);
            maxC = max(maxC, logTermsC[f]);
        }
        reduce(maxA, maxOp<scalar>());
        reduce(maxC, maxOp<scalar>());
        scalar sumA = 0, sumC = 0;
        forAll(p, f)
        {
            if (std::isfinite(maxA)) sumA += std::exp(logTermsA[f]-maxA);
            if (std::isfinite(maxC)) sumC += std::exp(logTermsC[f]-maxC);
        }
        reduce(sumA, sumOp<scalar>());
        reduce(sumC, sumOp<scalar>());
        const scalar logA = sumA>0 ? maxA+std::log(sumA) : negInf;
        const scalar logC = sumC>0 ? maxC+std::log(sumC) : negInf;
        targetCurrent_[e] = (nuE_[e] > 0 ? 1 : -1)*systemCurrent;
        // Always solve the controller more tightly than the outer test.
        const scalar rootTolerance = min
        (
            max(rootAbsTol_*area_[e], rootRelTol_*systemCurrent),
            scalar(0.01)*max(absTol_*area_[e], relTol_*systemCurrent)
        );

        try
        {
            const auto root = electroChemBV::solve
            (
                logA, logC, a, c, targetCurrent_[e], rootTolerance,
                phiS_[e]-phiRef, scalar(2)*R_*T_/F_, int(rootMaxIter_)
            );
            phiS_[e] = phiRef+root.x;
            rootIterations_[e] = root.iterations;
            fvsPatchScalarField& jn = electrodeCurrentDensity_.boundaryFieldRef()[patchi];
            const scalarField previousCurrent(jn);
            candidates[e].setSize(jn.size(), 0);
            scalarField& candidate=candidates[e];
            forAll(jn, f)
                candidate[f] = -electroChemBV::weightedCurrent
                    (i0_[e], a, c, phiS_[e]-p[f]-Ebase_[e], logCa[f], logCc[f]);
            // Remove only the root/roundoff integral error. The final BV
            // acceptance check still compares against the unmodified BV law.
            candidate += (-targetCurrent_[e]-gSum(candidate*areas))/area_[e];
            baseCurrent[e] = previousCurrent;
            baseCurrent[e] +=
                (-targetCurrent_[e]-gSum(previousCurrent*areas))/area_[e];
            potentialIncrement[e] = adjustCurrentCandidate
            (
                e, baseCurrent[e], candidate, logCa, logCc, historyValid
            );
        }
        catch (const std::exception& error)
        {
            FatalErrorInFunction << "BV electrode " << electrodeNames_[e]
                << ": " << error.what() << exit(FatalError);
        }
    }
    adjustCurrentCandidates(baseCurrent,candidates,potentialIncrement,historyValid);
    forAll(electrodeNames_,e)
    {
        const label patchi=patchIDs_[e];
        const scalarField& areas=mesh_.magSf().boundaryField()[patchi];
        residual[e]=candidates[e]-baseCurrent[e];
        if (previousResidual_[e].size()!=residual[e].size()) historyValid=false;
        if (historyValid)
        {
            forAll(residual[e],f)
            {
                const scalar old=previousResidual_[e][f];
                const scalar delta=residual[e][f]-old;
                numerator+=areas[f]*old*delta;
                denominator+=areas[f]*sqr(delta);
                oldNorm+=areas[f]*sqr(old);
                newNorm+=areas[f]*sqr(residual[e][f]);
            }
        }
    }
    reduce(historyValid, andOp<bool>());
    reduce(numerator, sumOp<scalar>());
    reduce(denominator, sumOp<scalar>());
    reduce(oldNorm, sumOp<scalar>());
    reduce(newNorm, sumOp<scalar>());
    activeRelaxation_ = relaxationMethod_ == "Aitken"
        ? electroChemBV::aitkenFactor
          (
              activeRelaxation_, currentRelaxation_, relaxationMin_,
              historyValid, numerator, denominator, oldNorm, newNorm
          )
        : currentRelaxation_;
    forAll(electrodeNames_, e)
    {
        const label patchi = patchIDs_[e];
        const scalarField& areas = mesh_.magSf().boundaryField()[patchi];
        fvsPatchScalarField& jn = electrodeCurrentDensity_.boundaryFieldRef()[patchi];
        // The first initialization has no previous physical current to mix.
        const scalar omega = initialized_ ? activeRelaxation_ : scalar(1);
        phiS_[e] += omega*potentialIncrement[e];
        forAll(jn, f) jn[f] = baseCurrent[e][f]+omega*residual[e][f];
        const scalar offset = (-targetCurrent_[e]-gSum(scalarField(jn)*areas))/area_[e];
        forAll(jn, f) jn[f] += offset;
        currentChange_[e]=0;
        appliedCurrentChange_[e]=0;
        forAll(jn,f)
        {
            currentChange_[e]=max(currentChange_[e],mag(residual[e][f]));
            appliedCurrentChange_[e]=max(appliedCurrentChange_[e],mag(jn[f]-baseCurrent[e][f]));
        }
        reduce(currentChange_[e],maxOp<scalar>());
        reduce(appliedCurrentChange_[e],maxOp<scalar>());
        metalPotentialChange_[e]=mag(phiS_[e]-previousPhiS[e]);
        previousResidual_[e] = residual[e];
    }
    haveResidual_ = initialized_;
    initialized_ = true;
    evaluated_ = false;
}

void ButlerVolmer::evaluateConstraint()
{
    const surfaceScalarField& diffusion = mesh_.lookupObject<surfaceScalarField>("jDiffFlux");
    const surfaceScalarField& conductivity = mesh_.lookupObject<surfaceScalarField>("kappaFace");
    converged_ = true;
    forAll(electrodeNames_, e)
    {
        const label patchi = patchIDs_[e];
        const fvPatchScalarField& p = phiE_.boundaryField()[patchi];
        const scalarField gradient(p.snGrad());
        const fvsPatchScalarField& jn = electrodeCurrentDensity_.boundaryField()[patchi];
        const scalarField& areas = mesh_.magSf().boundaryField()[patchi];
        const scalar a = alphaA_[e]*F_/(R_*T_);
        const scalar c = alphaC_[e]*F_/(R_*T_);
        scalarField logCa, logCc;
        logConcentrationFactors(e, logCa, logCc);
        bvResidual_[e] = 0;
        boundaryResidual_[e] = 0;
        scalar total = 0;
        try
        {
            forAll(jn, f)
            {
                const scalar bv = electroChemBV::weightedCurrent
                    (i0_[e],a,c,phiS_[e]-p[f]-Ebase_[e],logCa[f],logCc[f]);
                const scalar kappa = conductivity.boundaryField()[patchi][f];
                if (!finitePositive(kappa) || !finitePositive(areas[f]))
                    FatalErrorInFunction << "Invalid conductivity/area on electrode "
                        << electrodeNames_[e] << exit(FatalError);
                const scalar ionic = diffusion.boundaryField()[patchi][f]/areas[f]
                    -kappa*gradient[f];
                const scalar bvError = mag(jn[f]+bv);
                const scalar boundaryError = mag(jn[f]-ionic);
                if
                (
                    !std::isfinite(bvError) || !std::isfinite(boundaryError)
                 || bvError > currentTolerance(jn[f])
                 || boundaryError > currentTolerance(jn[f])
                ) converged_ = false;
                bvResidual_[e] = max(bvResidual_[e],bvError);
                boundaryResidual_[e] = max(boundaryResidual_[e],boundaryError);
                total -= jn[f]*areas[f]; // anodic-positive integrated BV current
            }
        }
        catch (const std::exception& error)
        {
            FatalErrorInFunction << "BV residual on " << electrodeNames_[e]
                << ": " << error.what() << exit(FatalError);
        }
        reduce(total,sumOp<scalar>());
        reduce(bvResidual_[e],maxOp<scalar>());
        reduce(boundaryResidual_[e],maxOp<scalar>());
        actualCurrent_[e] = total;
        const scalar integratedTolerance = max(absTol_*area_[e],relTol_*mag(targetCurrent_[e]));
        if (!std::isfinite(total) || mag(total-targetCurrent_[e]) > integratedTolerance)
            converged_ = false;
    }
    reduce(converged_,andOp<bool>());
    evaluated_ = true;
}

bool ButlerVolmer::converged() const
{
    if (!evaluated_) FatalErrorInFunction << "BV convergence requested before evaluation"
        << exit(FatalError);
    return converged_;
}

void ButlerVolmer::report() const
{
    if (picardOutputLevel(mesh_.time().controlDict()) == 0)
    {
        Info<< "    " << type() << ": converged="
            << (evaluated_ && converged_ ? "yes" : "no") << nl;
        if (!evaluated_)
        {
            Info<< "    Current state has not been evaluated" << nl;
            return;
        }
        forAll(electrodeNames_,e)
        {
            Info<< "    " << electrodeNames_[e]
                << ": max|BV residual|=" << bvResidual_[e]
                << " A/m2, max|ionic boundary residual|="
                << boundaryResidual_[e] << " A/m2" << nl;
            if (!converged_)
            {
                Info<< "    |deltaPhiS|=" << metalPotentialChange_[e]
                    << " V, relaxation=" << activeRelaxation_
                    << ", root iterations=" << rootIterations_[e] << nl;
            }
        }
        return;
    }
    Info<< "    " << type() << ": converged=" << (evaluated_ && converged_ ? "yes" : "no")
        << ", absTol=" << absTol_ << " A/m2, relTol=" << relTol_ << nl;
    if (!evaluated_)
    {
        Info<< "    Current state has not been evaluated" << nl;
        return;
    }
    forAll(electrodeNames_,e)
    {
        Info<< "    " << electrodeNames_[e] << ": max|BV residual|=" << bvResidual_[e]
            << " A/m2, max|ionic boundary residual|=" << boundaryResidual_[e]
            << " A/m2, |I-Itarget|=" << mag(actualCurrent_[e]-targetCurrent_[e]) << " A" << nl;
    }
    if (converged_) return;
    // The BV update precedes transport; these corrections produced the state
    // just tested. They are not a forecast of the next Picard correction.
    Info<< "    Applied BV update: relaxation=" << activeRelaxation_
        << " (" << relaxationMethod_ << ")" << nl;
    forAll(electrodeNames_,e)
    {
        Info<< "    " << electrodeNames_[e] << ": max|deltaJn|=" << currentChange_[e]
            << " A/m2, applied max|deltaJn|=" << appliedCurrentChange_[e]
            << " A/m2, |deltaPhiS|=" << metalPotentialChange_[e]
            << " V, root iterations=" << rootIterations_[e] << nl;
    }
}

void ButlerVolmer::writeFailureState() const
{
    // Unlike writeDiagnostics(), this is safe for an unconverged Picard state:
    // it exports only the frozen metal-potential values already held by BV.
    if (!initialized_) return;
    surfaceScalarField failurePhiS
    (
        IOobject("failure_phiS", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh_, dimensionedScalar("zero", phiE_.dimensions(), 0.0)
    );
    forAll(electrodeNames_, e)
    {
        fvsPatchScalarField& patch =
            failurePhiS.boundaryFieldRef()[patchIDs_[e]];
        forAll(patch, facei) patch[facei] = phiS_[e];
    }
    failurePhiS.write();
    if (Pstream::master())
    {
        Info<< "Failure electrode metal potentials [V]:";
        forAll(electrodeNames_, e)
            Info<< " " << electrodeNames_[e] << "=" << phiS_[e];
        Info<< nl;
    }
}

void ButlerVolmer::writeDiagnostics()
{
    // Accepted-state diagnostics only. Never solve a root or evaluate a BC here.
    const dictionary& control=mesh_.time().controlDict();
    if (!control.found("potential")) return;
    const dictionary& settings=control.subDict("potential");
    const dictionary* print=settings.found("print") ? &settings.subDict("print") : nullptr;
    const dictionary* write=settings.found("write") ? &settings.subDict("write") : nullptr;
    const auto enabled=[](const dictionary* d,const word& key)
    { return d && d->getOrDefault<Switch>(key,false); };
    const bool printPhiS=enabled(print,"phiS"), printEq=enabled(print,"Eeq");
    const bool printEta=enabled(print,"eta"), printCell=enabled(print,"cellVoltage");
    const bool printBudget=enabled(print,"voltageBudget");
    const bool printRef=enabled(print,"Eref"), printEtaRef=enabled(print,"etaRef");
    const bool writePhiS=enabled(write,"phiS"), writeEq=enabled(write,"Eeq");
    const bool writeEta=enabled(write,"eta"), writeCell=enabled(write,"cellVoltage");
    const bool writeRef=enabled(write,"Eref"), writeEtaRef=enabled(write,"etaRef");
    const bool outputTime=mesh_.time().writeTime();
    const bool writeElectrodes=outputTime && (writePhiS||writeEq||writeEta||writeRef||writeEtaRef);
    if (!(printPhiS||printEq||printEta||printCell||printBudget||printRef||printEtaRef
       ||writeElectrodes||(outputTime&&writeCell))) return;
    if (!evaluated_||!converged_)
        FatalErrorInFunction << "Electrode output requires an accepted current state" << exit(FatalError);

    const scalar nan=std::numeric_limits<scalar>::quiet_NaN();
    const label n=electrodeNames_.size();
    scalarList meanPhiE(n,0), meanEq(n,0), meanEta(n,0), meanEtaRef(n,0);
    scalarList minEta(n,GREAT),maxEta(n,-GREAT);
    List<bool> equilibriumValid(n,true);
    List<scalarField> eqFaces(n),etaFaces(n),etaRefFaces(n),validFaces(n);
    label anode=-1,cathode=-1;
    forAll(electrodeNames_,e)
    {
        if (nuE_[e]>0) anode=e; else cathode=e;
        const label patchi=patchIDs_[e];
        const scalarField& areas=mesh_.magSf().boundaryField()[patchi];
        const fvPatchScalarField& p=phiE_.boundaryField()[patchi];
        const scalar area=gSum(areas);
        scalarField logCa,logCc;
        logConcentrationFactors(e,logCa,logCc);
        eqFaces[e].setSize(p.size(),0); etaFaces[e].setSize(p.size(),0);
        etaRefFaces[e].setSize(p.size(),0); validFaces[e].setSize(p.size(),0);
        scalar eqIntegral=0,etaIntegral=0,etaRefIntegral=0;
        bool valid=true;
        const scalar aPlusC=(alphaA_[e]+alphaC_[e])*F_/(R_*T_);
        forAll(p,f)
        {
            const scalar etaRef=phiS_[e]-p[f]-Ebase_[e];
            etaRefFaces[e][f]=etaRef;
            etaRefIntegral+=areas[f]*etaRef;
            if (std::isfinite(logCa[f])&&std::isfinite(logCc[f]))
            {
                const scalar eq=Ebase_[e]+(logCc[f]-logCa[f])/aPlusC;
                const scalar eta=phiS_[e]-p[f]-eq;
                eqFaces[e][f]=eq; etaFaces[e][f]=eta; validFaces[e][f]=1;
                eqIntegral+=areas[f]*eq; etaIntegral+=areas[f]*eta;
                minEta[e]=min(minEta[e],eta);maxEta[e]=max(maxEta[e],eta);
            }
            else valid=false; // At extinction there is no finite local equilibrium.
        }
        reduce(valid,andOp<bool>());
        reduce(eqIntegral,sumOp<scalar>());reduce(etaIntegral,sumOp<scalar>());
        reduce(etaRefIntegral,sumOp<scalar>());
        reduce(minEta[e],minOp<scalar>());reduce(maxEta[e],maxOp<scalar>());
        equilibriumValid[e]=valid;
        meanPhiE[e]=gSum(areas*scalarField(p))/area;
        meanEtaRef[e]=etaRefIntegral/area;
        meanEq[e]=valid ? eqIntegral/area : nan;
        meanEta[e]=valid ? etaIntegral/area : nan;
        if (!valid) {minEta[e]=nan;maxEta[e]=nan;}
    }
    const bool valid=equilibriumValid[anode]&&equilibriumValid[cathode];
    const scalar cell=phiS_[anode]-phiS_[cathode];
    const scalar electrolyte=meanPhiE[anode]-meanPhiE[cathode];
    electroChemBV::VoltageBudget<scalar> budget{cell,nan,nan,electrolyte,nan,nan};
    if (valid) budget=electroChemBV::voltageBudget
    (
        phiS_[anode],phiS_[cathode],meanEq[anode],meanEq[cathode],
        meanEta[anode],meanEta[cathode],meanPhiE[anode],meanPhiE[cathode]
    );
    const scalar eqRef=Ebase_[anode]-Ebase_[cathode];
    const scalar concentration=valid ? budget.equilibrium-eqRef : nan;
    const scalar excessRef=cell-eqRef;
    const auto printElectrodes=[&](const char* name,const scalarList& values)
    {
        Info<< "  " << name << ":";
        forAll(electrodeNames_,e) Info<< " " << electrodeNames_[e] << "=" << values[e] << " V";
        Info<< nl;
    };
    if (printPhiS) printElectrodes("phiS",phiS_);
    if (printEq) printElectrodes("Eeq",meanEq);
    if (printRef) printElectrodes("Eref",Ebase_);
    if (printEta)
        Info<< "  eta (activation): " << budget.activation << " V ("
            << electrodeNames_[anode] << " mean=" << meanEta[anode] << " V, "
            << electrodeNames_[cathode] << " mean=" << meanEta[cathode] << " V)" << nl;
    if (printEtaRef) printElectrodes("etaRef mean",meanEtaRef);
    if (printCell) Info<< "  cellVoltage: " << cell << " V" << nl;
    if (printBudget)
    {
        Info<< "  voltageBudget [V]: Veq=" << budget.equilibrium
            << ", Vactivation=" << budget.activation << ", Velectrolyte=" << electrolyte
            << ", Vexcess=" << budget.excess << ", closure=" << budget.closure;
        if (referenceState_) Info<< ", VeqRef=" << eqRef << ", Vconcentration=" << concentration
            << ", VexcessRef=" << excessRef << ", equilibriumValid=" << valid;
        Info<< nl;
    }

    // Fields contain zero placeholders off electrodes and, for Eeq/eta only,
    // on faces lacking a finite equilibrium. Consult equilibriumValidity.
    const auto writeSurface=[&](const word& name,const label kind)
    {
        surfaceScalarField field
        (
            IOobject(name,mesh_.time().timeName(),mesh_,IOobject::NO_READ,IOobject::NO_WRITE,false),
            mesh_,dimensionedScalar("zero",kind>=6 ? dimless : phiE_.dimensions(),0.0)
        );
        forAll(electrodeNames_,e)
        {
            fvsPatchScalarField& patch=field.boundaryFieldRef()[patchIDs_[e]];
            forAll(patch,f)
            {
                if (kind==1) patch[f]=phiS_[e];
                else if (kind==2) patch[f]=eqFaces[e][f];
                else if (kind==3) patch[f]=etaFaces[e][f];
                else if (kind==4) patch[f]=Ebase_[e];
                else if (kind==5) patch[f]=etaRefFaces[e][f];
                else if (kind==6) patch[f]=1;
                else patch[f]=validFaces[e][f];
            }
        }
        field.write();
    };
    if (writeElectrodes)
    {
        if (writePhiS) writeSurface("phiS",1);
        if (writeEq) writeSurface("Eeq",2);
        if (writeEta) writeSurface("eta",3);
        if (writeRef) writeSurface("Eref",4);
        if (writeEtaRef) writeSurface("etaRef",5);
        writeSurface("electrodePotentialMask",6);
        if (referenceState_&&(writeEq||writeEta)) writeSurface("equilibriumValidity",7);
    }
    // Combined, append-only electrode log; one row per accepted write time.
    // Reopen at each write to preserve previous rows across solver restarts.
    if (!Pstream::master() || !(writeElectrodes || (outputTime && writeCell)))
        return;

    const fileName dir(mesh_.time().globalPath()/"postProcessing"/"electrodes");
    mkDir(dir);
    const fileName path(dir/"electrodes.dat");
    std::ifstream existing(path.c_str());
    const bool writeHeader = existing.peek() == std::ifstream::traits_type::eof();
    existing.close();

    std::ofstream electrodeLog(path.c_str(), std::ios::app);
    if (!electrodeLog)
        FatalErrorInFunction << "Cannot open electrode log " << path
            << exit(FatalError);
    electrodeLog << std::setprecision(12);
    if (writeHeader)
    {
        electrodeLog
            << "# Potentials [V], currents [A], area means; oxidation-positive current\n"
            << "# anode=" << electrodeNames_[anode]
            << " cathode=" << electrodeNames_[cathode] << "\n"
            << "# time Vcell Veq Vactivation Velectrolyte Vexcess closure";
        if (referenceState_)
            electrodeLog << " VeqRef Vconcentration VexcessRef equilibriumValid";
        forAll(electrodeNames_, e)
        {
            const word& name = electrodeNames_[e];
            electrodeLog << " phiS_" << name << " phiEmean_" << name
                << " Eeq_" << name << " etaMin_" << name
                << " etaMean_" << name << " etaMax_" << name
                << " Iapplied_" << name << " Itarget_" << name;
            if (referenceState_)
                electrodeLog << " Eref_" << name << " etaRefMean_" << name
                    << " equilibriumValid_" << name;
        }
        electrodeLog << '\n';
    }
    electrodeLog << mesh_.time().value() << ' ' << cell << ' '
        << budget.equilibrium << ' ' << budget.activation << ' '
        << electrolyte << ' ' << budget.excess << ' ' << budget.closure;
    if (referenceState_)
        electrodeLog << ' ' << eqRef << ' ' << concentration << ' '
            << excessRef << ' ' << valid;
    forAll(electrodeNames_, e)
    {
        electrodeLog << ' ' << phiS_[e] << ' ' << meanPhiE[e]
            << ' ' << meanEq[e] << ' ' << minEta[e]
            << ' ' << meanEta[e] << ' ' << maxEta[e]
            << ' ' << actualCurrent_[e] << ' ' << targetCurrent_[e];
        if (referenceState_)
            electrodeLog << ' ' << Ebase_[e] << ' ' << meanEtaRef[e]
                << ' ' << equilibriumValid[e];
    }
    electrodeLog << '\n';
    electrodeLog.flush();
    if (!electrodeLog)
        FatalErrorInFunction << "Cannot write electrode log " << path
            << exit(FatalError);

}

} // namespace Foam

