// SPDX-License-Identifier: GPL-3.0-or-later
#include "dynamicJump.H"
#include <algorithm>
#include "cyclicFvPatch.H"
#include "processorCyclicPolyPatch.H"
#include "processorPolyPatch.H"
#include "fvPatchFieldMapper.H"
#include "addToRunTimeSelectionTable.H"
#include "PstreamReduceOps.H"
#include "IOdictionary.H"
#include "Time.H"
#include "OSspecific.H"
#include <cmath>
#include <fstream>
#include <iomanip>

namespace Foam
{
makePatchTypeField(fvPatchScalarField, dynamicJump);

dynamicJump::dynamicJump
(
    const fvPatch& p, const DimensionedField<scalar, volMesh>& iF
)
:
    Base(p, iF), outletPatch_(), sourcePatches_(),
    minFlowRate_(1e-20), fractionToBoundary_(1)
{}

dynamicJump::dynamicJump
(
    const fvPatch& p, const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    Base(p, iF, dict), outletPatch_(), sourcePatches_(),
    minFlowRate_(dict.getOrDefault<scalar>("minFlowRate", 1e-20)),
    fractionToBoundary_(dict.getOrDefault<scalar>("fractionToBoundary", 1))
{
    if (cyclicPatch().owner())
    {
        outletPatch_ = dict.get<word>("outletPatch");
        sourcePatches_ = dict.getOrDefault<wordList>("sourcePatches", wordList());
        if (!std::isfinite(minFlowRate_) || minFlowRate_ <= 0
         || !std::isfinite(fractionToBoundary_)
         || fractionToBoundary_ <= 0 || fractionToBoundary_ > 1
         || dict.found("minJump") || dict.found("relax"))
        {
            FatalIOErrorInFunction(dict)
                << "dynamicJump requires minFlowRate > 0, "
                << "0 < fractionToBoundary <= 1; inherited minJump and relax "
                << "must not be specified (signed jump)." << exit(FatalIOError);
        }
    }
}

dynamicJump::dynamicJump
(
    const dynamicJump& rhs, const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF, const fvPatchFieldMapper& m
)
:
    Base(rhs, p, iF, m), outletPatch_(rhs.outletPatch_),
    sourcePatches_(rhs.sourcePatches_), minFlowRate_(rhs.minFlowRate_),
    fractionToBoundary_(rhs.fractionToBoundary_)
{}

dynamicJump::dynamicJump(const dynamicJump& rhs)
:
    Base(rhs), outletPatch_(rhs.outletPatch_), sourcePatches_(rhs.sourcePatches_),
    minFlowRate_(rhs.minFlowRate_), fractionToBoundary_(rhs.fractionToBoundary_)
{}

dynamicJump::dynamicJump
(
    const dynamicJump& rhs, const DimensionedField<scalar, volMesh>& iF
)
:
    Base(rhs, iF), outletPatch_(rhs.outletPatch_),
    sourcePatches_(rhs.sourcePatches_), minFlowRate_(rhs.minFlowRate_),
    fractionToBoundary_(rhs.fractionToBoundary_)
{}

// Equal-pitch orthogonal periods. q and target use the configured outlet
// direction. Bounds and native use fixedJump's neighbour-minus-owner sign.
bool dynamicJump::projectJumps
(
    List<jumpPair>& pairs, scalar source, scalar threshold,
    scalar& alpha, scalar& exported, bool& low
)
{
    if (pairs.empty() || !std::isfinite(source)
        || !std::isfinite(threshold) || threshold <= 0) return false;
    scalar norm = 0;
    for (const auto& p : pairs)
    {
        if (!std::isfinite(p.q) || !std::isfinite(p.lower)
            || !std::isfinite(p.upper) || p.lower > 0 || p.upper < 0
            || std::abs(p.sign) != 1) return false;
        norm = std::hypot(norm, p.q);
    }
    if (!std::isfinite(norm)) return false;
    low = norm < threshold;
    alpha = low ? 0 : 1;
    exported = 0;
    for (auto& p : pairs)
    {
        if (low || p.q == 0) p.target = 0;
        else if (pairs.size() == 1) p.target = source/p.q;
        else p.target = (source/norm)*(p.q/norm);
        if (!std::isfinite(p.target)) return false;
        const scalar j = p.sign*p.target;
        if (j > p.upper) alpha = std::min(alpha, p.upper/j);
        if (j < p.lower) alpha = std::min(alpha, p.lower/j);
    }
    for (auto& p : pairs)
    {
        const scalar j = p.sign*p.target;
        // Exact legacy clamp for a single pair. Guard roundoff at shared bounds.
        p.native = std::max(p.lower, std::min(p.upper, pairs.size()==1 ? j : alpha*j));
        exported += p.q*p.sign*p.native;
    }
    return std::isfinite(exported);
}

void dynamicJump::updateCoeffs()
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();

    // Deliberately do not use updated() to gate the explicit phase:
    // correctBoundaryConditions() and matrix assembly have their own
    // updated flags. All ordinary calls simply delegate to the base.
    if
    (
        !cyclicPatch().owner()
     || !mesh.foundObject<IOdictionary>("speciesBoundaryUpdate")
    )
    {
        Base::updateCoeffs();
        return;
    }

    IOdictionary& phase =
        mesh.lookupObjectRef<IOdictionary>("speciesBoundaryUpdate");
    if (phase.get<word>("field") != internalField().name())
    {
        Base::updateCoeffs();
        return;
    }

    if
    (
        phase.get<Switch>("potentialActive")
     || phase.get<Switch>("localTimeStepping")
     || phase.get<Switch>("speciesOptions")
     || phase.get<Switch>("meshChanging")
     || phase.get<word>("timeScheme") != "Euler"
    )
    {
        FatalErrorInFunction
            << "dynamicJump initial model supports static meshes, Euler, "
            << "no electric migration, and no active species fvOptions."
            << exit(FatalError);
    }

    // Explicit, deterministic entry on every rank. No state persists across
    // Picard assemblies. Support the old single-owner solver as well.
    labelList owners(1, patch().index());
    if (phase.found("offsetOwners")) owners = phase.get<labelList>("offsetOwners");
    if (owners.empty() || owners.size() > 3)
        FatalErrorInFunction << "Expected one to three Cartesian offset pairs"
            << exit(FatalError);
    if (phase.found("offsetGroupApplied"))
    {
        Base::updateCoeffs();
        return;
    }
    if (owners[0] != patch().index())
        FatalErrorInFunction << "Offset group must start at the first owner"
            << exit(FatalError);

    volScalarField& c = mesh.lookupObjectRef<volScalarField>(internalField().name());
    const surfaceScalarField& phi =
        mesh.lookupObject<surfaceScalarField>(phase.get<word>("phiName"));
    List<jumpPair> pairs(owners.size());
    scalarList ownMins(owners.size(), GREAT), otherMins(owners.size(), GREAT);
    labelList counts(owners.size(), 0);
    scalar totalScale = 0;
    forAll(owners, k)
    {
        const label owner = owners[k];
        const auto& bc = refCast<const dynamicJump>(c.boundaryField()[owner]);
        if (!bc.cyclicPatch().owner() || bc.sourcePatches_ != sourcePatches_
         || bc.minFlowRate_ != minFlowRate_ || (k && owner <= owners[k-1]))
            FatalErrorInFunction << c.name()
                << ": use ordered owners, identical sourcePatches and minFlowRate"
                << exit(FatalError);
        const label nbr = bc.cyclicPatch().neighbPatchID();
        if (!isA<dynamicJump>(c.boundaryField()[nbr])
         || (bc.outletPatch_ != mesh.boundary()[owner].name()
             && bc.outletPatch_ != mesh.boundary()[nbr].name()))
        {
            FatalErrorInFunction << c.name()
                << ": both cyclic sides must use dynamicJump and outletPatch "
                << "must identify one of them." << exit(FatalError);
        }

        // Reject split offsets: processorCyclic does not transfer this jump.
        label splitFaces = 0;
        forAll(mesh.boundaryMesh(), p)
        {
            const polyPatch& pp = mesh.boundaryMesh()[p];
            if (isA<processorCyclicPolyPatch>(pp))
            {
                const auto& pc = refCast<const processorCyclicPolyPatch>(pp);
                if (pc.referPatchID() == owner || pc.referPatchID() == nbr)
                    splitFaces += pp.size();
            }
        }
        reduce(splitFaces, sumOp<label>());
        if (splitFaces)
        {
            FatalErrorInFunction << c.name() << ": " << splitFaces
                << " processorCyclic faces split the dynamicJump pair. "
                << "Preserve both patches or run serial." << exit(FatalError);
        }
        label nFaces = bc.patch().size();
        reduce(nFaces, sumOp<label>());
        if (!nFaces)
            FatalErrorInFunction << "Empty dynamicJump pair" << exit(FatalError);

        const bool ownerOut = bc.patch().name() == bc.outletPatch_;
        const label out = ownerOut ? owner : nbr;
        const label in = ownerOut ? nbr : owner;

        const scalar Q = gSum(phi.boundaryField()[out]);
        const scalar inQ = gSum(phi.boundaryField()[in]);
        const scalar flowScale = gSum(mag(phi.boundaryField()[out]))
                               + gSum(mag(phi.boundaryField()[in]));
        if (mag(inQ + Q) > 1e-8*flowScale + minFlowRate_)
            FatalErrorInFunction << c.name()
                << ": unmatched volumetric flux on jump pair, in/out = "
                << inQ << '/' << Q << exit(FatalError);
        counts[k] = nFaces;
        totalScale += flowScale;
        auto& pair = pairs[k];
        pair.q = Q;
        pair.sign = ownerOut ? -1 : 1;
        const tmp<scalarField> own = c.boundaryField()[owner].patchInternalField();
        const tmp<scalarField> other = c.boundaryField()[nbr].patchInternalField();
        forAll(own(), f) ownMins[k] = min(ownMins[k], own()[f]);
        forAll(other(), f) otherMins[k] = min(otherMins[k], other()[f]);
        reduce(ownMins[k], minOp<scalar>());
        reduce(otherMins[k], minOp<scalar>());
        pair.lower = -max(scalar(0), ownMins[k])*bc.fractionToBoundary_;
        pair.upper = max(scalar(0), otherMins[k])*bc.fractionToBoundary_;
    }

    // Data come from the frozen transport assembly, not reaction-specific
    // objects. Local rates are reduced here on all ranks.
    scalar volumeSource = phase.get<scalar>("volumeSourceRate");
    reduce(volumeSource, sumOp<scalar>());
    const scalarList wallRates(phase.get<scalarList>("wallDiffusionRates"));
    if (wallRates.size() != mesh.boundary().size())
        FatalErrorInFunction << "Invalid wallDiffusionRates size"
            << exit(FatalError);
    scalar surfaceSource = 0;
    forAll(sourcePatches_, j)
    {
        const label p = mesh.boundaryMesh().findPatchID(sourcePatches_[j]);
        if (p < 0 || mesh.boundaryMesh()[p].coupled())
            FatalErrorInFunction << "Invalid non-coupled source patch "
                << sourcePatches_[j] << exit(FatalError);
        for (label k = 0; k < j; ++k)
            if (sourcePatches_[k] == sourcePatches_[j])
                FatalErrorInFunction << "Duplicate source patch "
                    << sourcePatches_[j] << exit(FatalError);
        const scalar sourceFlow = gSum(mag(phi.boundaryField()[p]));
        if (sourceFlow > 1e-8*totalScale + minFlowRate_)
            FatalErrorInFunction << "sourcePatches must be impermeable: "
                << sourcePatches_[j] << exit(FatalError);
        surfaceSource += wallRates[p];
    }
    reduce(surfaceSource, sumOp<scalar>());

    scalar alpha = 0, exported = 0;
    bool lowFlow = false;
    if (!projectJumps(pairs, volumeSource + surfaceSource,
                      minFlowRate_, alpha, exported, lowFlow))
        FatalErrorInFunction << "Invalid projection for " << c.name()
            << exit(FatalError);
    auto& boundary = c.boundaryFieldRef(false);
    forAll(owners, k)
    {
        const auto& pair = pairs[k];
        refCast<dynamicJump>(boundary[owners[k]]).applyProjected
        (
            c, phi, counts[k], ownMins[k], otherMins[k], pair.q,
            volumeSource, surfaceSource, pair.target, pair.native, lowFlow,
            owners.size() > 1, k == 0, alpha, exported
        );
    }
    phase.add("offsetGroupApplied", Switch(true));
    Base::updateCoeffs();
}

void dynamicJump::applyProjected
(
    const volScalarField& c, const surfaceScalarField& phi, label nFaces,
    scalar ownMin, scalar otherMin, scalar Q, scalar volumeSource,
    scalar surfaceSource, scalar target, scalar J, bool lowFlow,
    bool multi, bool first, scalar alpha, scalar exported
)
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const label owner = patch().index();
    const label nbr = cyclicPatch().neighbPatchID();
    const bool ownerOut = patch().name() == outletPatch_;
    const label out = ownerOut ? owner : nbr;
    const label in = ownerOut ? nbr : owner;
    const scalar sign = ownerOut ? -1 : 1;
    const scalar requested = sign*target;
    setJump(J);

    // The jump itself is independent of diagnostics. Both switches are
    // false by default; skip all additional capacity reductions when off.
    const Time& runTime = mesh.time();
    const dictionary& controls = runTime.controlDict();
    const dictionary* diagnostics = controls.found("diagnostics")
        ? &controls.subDict("diagnostics") : nullptr;
    const dictionary* jumpDiagnostics =
        diagnostics && diagnostics->found("dynamicJump")
        ? &diagnostics->subDict("dynamicJump") : nullptr;
    const bool printJump = jumpDiagnostics
        && jumpDiagnostics->getOrDefault<Switch>("print", false);
    const bool logJump = jumpDiagnostics
        && jumpDiagnostics->getOrDefault<Switch>("log", false);

    bool logTime = false;
    if (logJump)
    {
        const scalar interval =
            diagnostics->getOrDefault<scalar>("logInterval", 1.0);
        if (!std::isfinite(interval) || interval <= SMALL)
            FatalIOErrorInFunction(*diagnostics)
                << "diagnostics.logInterval must be finite and positive"
                << exit(FatalIOError);

        // A selected time crosses a physical-time logging boundary
        // measured from this run's startTime. All Picard assemblies
        // at that time are logged, independently of field writeInterval.
        const scalar elapsed = runTime.value() - runTime.startTime().value();
        const scalar tol = 10*SMALL*max(mag(runTime.value()), scalar(1));
        const scalar previous = elapsed - runTime.deltaTValue();
        logTime = std::floor((elapsed + tol)/interval)
            > std::floor((max(scalar(0), previous) + tol)/interval);
    }
    if (!printJump && !logTime)
    {
        return;
    }

    if (multi && first)
    {
        const scalar source = volumeSource + surfaceSource;
        if (printJump)
            Info<< "dynamicJumpGroup: " << c.name()
                << " source=" << source << " alpha=" << alpha
                << " modelExport=" << exported << " unexported=" << source-exported
                << " lowFlow=" << lowFlow << nl;
    }
    const tmp<scalarField> own = c.boundaryField()[owner].patchInternalField();
    const tmp<scalarField> other = c.boundaryField()[nbr].patchInternalField();

    if (printJump)
    {
        Info<< "dynamicJump: " << c.name()
            << " time=" << mesh.time().timeName()
            << " outlet=" << outletPatch_ << " Q=" << Q
            << " Svol=" << volumeSource << " Swall=" << surfaceSource
            << " target=" << target << " applied=" << sign*J
            << " nativeJump=" << J
            << " modelExport=" << Q*sign*J
            << " limited=" << (J != requested) << " lowFlow=" << lowFlow << nl;

    }

    // Diagnostic only: quantify available concentration on the side
    // from which the signed offset would subtract. Use that side's own
    // phi and cell values, so no additional cyclic face mapping is needed.
    const bool donorOut = target > 0 || (target == 0 && Q >= 0);
    const label donor = donorOut ? out : in;
    const bool donorOwner = donor == owner;
    const scalarField& available = donorOwner ? own() : other();
    const scalarField& donorFlux = phi.boundaryField()[donor];
    const scalarField& areas = mesh.magSf().boundaryField()[donor];

    // Positive qAligned means flow in the net-flow direction; the donor
    // can be the nominal inlet for a negative target. Backflow is
    // quantified separately and not included in forward-only capacity.
    const scalar qSign = (Q < 0 ? -1 : 1)*(donorOut ? 1 : -1);
    scalar qForward = 0, qReverse = 0, area = 0, areaC = 0;
    scalar forwardC = 0, forwardCapacity = 0, limitedForwardFlow = 0;
    scalar availableMax = -GREAT;
    label limitedFaces = 0, forwardFaces = 0, limitedForwardFaces = 0;

    forAll(available, f)
    {
        const scalar cf = available[f];
        const scalar cap = fractionToBoundary_*max(scalar(0), cf);
        const scalar q = qSign*donorFlux[f];
        const scalar qPos = max(scalar(0), q);
        qForward += qPos;
        qReverse += max(scalar(0), -q);
        area += areas[f];
        areaC += areas[f]*cf;
        forwardC += qPos*cf;
        forwardCapacity += qPos*cap;
        availableMax = max(availableMax, cf);
        if (q > 0) ++forwardFaces;
        if (cap < mag(target))
        {
            ++limitedFaces;
            limitedForwardFlow += qPos;
            if (q > 0) ++limitedForwardFaces;
        }
    }

    reduce(qForward, sumOp<scalar>());
    reduce(qReverse, sumOp<scalar>());
    reduce(area, sumOp<scalar>());
    reduce(areaC, sumOp<scalar>());
    reduce(forwardC, sumOp<scalar>());
    reduce(forwardCapacity, sumOp<scalar>());
    reduce(limitedForwardFlow, sumOp<scalar>());
    reduce(availableMax, maxOp<scalar>());
    reduce(limitedFaces, sumOp<label>());
    reduce(forwardFaces, sumOp<label>());
    reduce(limitedForwardFaces, sumOp<label>());

    const scalar availableMin = donorOwner ? ownMin : otherMin;
    const scalar uniformCapacity =
        mag(Q)*fractionToBoundary_*max(scalar(0), availableMin);
    const scalar requiredRate = multi ? mag(Q*target) : mag(volumeSource + surfaceSource);

    // All rates here are magnitudes. forwardCapacity is a hypothetical
    // bound if the offset is zero on reverse/zero-flow faces. It is not
    // an applied jump or a measurement of the actual matrix flux.
    // Ratios of -1 indicate no meaningful denominator.
    if (printJump)
    {
        Info<< "dynamicJumpCapacity: " << c.name()
            << " time=" << mesh.time().timeName()
            << " donor=" << mesh.boundary()[donor].name()
            << " cMin=" << availableMin << " cMax=" << availableMax
            << " cAreaMean=" << (area > 0 ? areaC/area : -1)
            << " cForwardMean=" << (qForward > 0 ? forwardC/qForward : -1)
            << " Qforward=" << qForward << " Qreverse=" << qReverse
            << " reverseFlowFraction="
            << (qForward + qReverse > 0 ? qReverse/(qForward + qReverse) : -1)
            << " requiredRate=" << requiredRate
            << " uniformCapacity=" << uniformCapacity
            << " forwardCapacity=" << forwardCapacity
            << " proportionalAlphaRequired="
            << (forwardCapacity > 0 ? requiredRate/forwardCapacity : -1)
            << " limitedFaces=" << limitedFaces << " totalFaces=" << nFaces
            << " limitedForwardFaces=" << limitedForwardFaces
            << " forwardFaces=" << forwardFaces
            << " limitedForwardFlowFraction="
            << (qForward > 0 ? limitedForwardFlow/qForward : -1)
            << " lowFlow=" << lowFlow << nl;

    }

    if (logTime && Pstream::master())
    {
        const fileName directory =
            runTime.globalPath()/"postProcessing"/"diagnostics";
        mkDir(directory);
        const fileName path = directory/"dynamicJump.dat";
        std::ifstream previous(path.c_str());
        const bool empty = !previous.good()
            || previous.peek() == std::ifstream::traits_type::eof();
        previous.close();

        std::ofstream output(path.c_str(), std::ios::app);
        if (!output)
            FatalErrorInFunction << "Cannot open " << path
                << exit(FatalError);

        if (empty)
            output << "# time field outlet donor Q_m3_s Svol_mol_s Swall_mol_s "
                << "target_mol_m3 applied_mol_m3 nativeJump_mol_m3 "
                << "modelExport_mol_s limited lowFlow "
                << "cMin_mol_m3 cMax_mol_m3 cAreaMean_mol_m3 "
                << "cForwardMean_mol_m3 Qforward_m3_s Qreverse_m3_s "
                << "reverseFlowFraction requiredRate_mol_s "
                << "uniformCapacity_mol_s forwardCapacity_mol_s "
                << "proportionalAlphaRequired limitedFaces totalFaces "
                << "limitedForwardFaces forwardFaces limitedForwardFlowFraction"
                << '\n';

        if (multi && first)
        {
            output << std::setprecision(12) << "# group time=" << runTime.value()
                   << " field=" << c.name().c_str() << " alpha=" << alpha
                   << " source=" << volumeSource + surfaceSource
                   << " modelExport=" << exported
                   << " unexported=" << volumeSource + surfaceSource - exported
                   << " lowFlow=" << lowFlow << '\n';
        }
        output << std::setprecision(12)
            << runTime.value() << ' ' << c.name().c_str() << ' '
            << outletPatch_.c_str() << ' '
            << mesh.boundary()[donor].name().c_str() << ' '
            << Q << ' ' << volumeSource << ' ' << surfaceSource << ' '
            << target << ' ' << sign*J << ' ' << J << ' '
            << Q*sign*J << ' ' << (J != requested) << ' ' << lowFlow << ' '
            << availableMin << ' ' << availableMax << ' '
            << (area > 0 ? areaC/area : -1) << ' '
            << (qForward > 0 ? forwardC/qForward : -1) << ' '
            << qForward << ' ' << qReverse << ' '
            << (qForward + qReverse > 0 ? qReverse/(qForward + qReverse) : -1)
            << ' ' << requiredRate << ' ' << uniformCapacity << ' '
            << forwardCapacity << ' '
            << (forwardCapacity > 0 ? requiredRate/forwardCapacity : -1)
            << ' ' << limitedFaces << ' ' << nFaces << ' '
            << limitedForwardFaces << ' ' << forwardFaces << ' '
            << (qForward > 0 ? limitedForwardFlow/qForward : -1) << '\n';
        output.flush();
        if (!output)
            FatalErrorInFunction << "Cannot write " << path
                << exit(FatalError);
    }

}

void dynamicJump::write(Ostream& os) const
{
    Base::write(os);
    if (cyclicPatch().owner())
    {
        os.writeEntry("outletPatch", outletPatch_);
        os.writeEntry("sourcePatches", sourcePatches_);
        os.writeEntry("minFlowRate", minFlowRate_);
        os.writeEntry("fractionToBoundary", fractionToBoundary_);
    }
}
} // namespace Foam

