#include "microbialMonod.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

namespace Foam
{

defineTypeNameAndDebug(microbialMonod, 0);
addToRunTimeSelectionTable(reactionModel, microbialMonod, dictionary);

microbialMonod::microbialMonod
(
    const word& name,
    const dictionary& dict,
    const wordList& species
)
:
    reactionModel(name),
    substrateIndices_(),
    forms_(),
    K_(),
    cThreshold_(),
    value_(dict.get<scalar>("value")),
    X_(dict.found("biomass") ? dict.subDict("biomass").get<scalar>("planktonic")
                              : dict.get<scalar>("X")),
    Xfilm_(dict.found("biomass") ? dict.subDict("biomass").get<scalar>("biofilm") : X_),
    filmIndicator_(nullptr),
    semiImplicit_(false)
{
    if (dict.found("sourceTreatment") && dict.found("timestepping"))
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << name_ << ": specify only sourceTreatment, "
            << "not both sourceTreatment and timestepping" << exit(FatalIOError);
    }
    const word treatment
    (
        dict.lookupOrDefault<word>
        (
            "sourceTreatment",
            dict.lookupOrDefault<word>("timestepping", "explicit")
        )
    );
    if (treatment != "explicit" && treatment != "semiImplicit")
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << name_ << ": unsupported sourceTreatment "
            << treatment << "; expected explicit or semiImplicit"
            << exit(FatalIOError);
    }
    semiImplicit_ = treatment == "semiImplicit";

    if (dict.found("biomass") && dict.found("X"))
    {
        FatalIOErrorInFunction(dict)
            << "Specify either X or biomass, not both" << exit(FatalIOError);
    }
    // Reject the old list-based syntax rather than silently ignoring it.
    if
    (
        dict.found("qMax") || dict.found("k1")
     || dict.found("substrates") || dict.found("K")
     || dict.found("C_threshold") || dict.found("c_threshold")
    )
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << name_
            << ": use rateBasis/value and per-species form, K and c_threshold "
            << "entries in the species dictionary; old top-level kinetic "
            << "entries are not supported" << exit(FatalIOError);
    }

    const word rateBasis(dict.get<word>("rateBasis"));
    if (rateBasis != "maximumSpecificRate" && rateBasis != "firstOrderRateConstant")
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << name_ << ": unknown rateBasis " << rateBasis
            << "; expected maximumSpecificRate or firstOrderRateConstant"
            << exit(FatalIOError);
    }

    if (!std::isfinite(value_) || value_ < 0 || !std::isfinite(X_) || X_ < 0 || !std::isfinite(Xfilm_) || Xfilm_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << name_ << ": value and X must be finite "
            << "and non-negative" << exit(FatalIOError);
    }

    const dictionary& speciesDict = dict.subDict("species");
    const wordList substrates(speciesDict.toc());
    if (substrates.empty())
    {
        FatalIOErrorInFunction(speciesDict)
            << "Reaction " << name_ << " requires at least one species term"
            << exit(FatalIOError);
    }

    substrateIndices_.setSize(substrates.size());
    forms_.setSize(substrates.size());
    K_.setSize(substrates.size(), 0.0);
    cThreshold_.setSize(substrates.size(), 0.0);
    label nFirstOrder = 0;

    forAll(substrates, i)
    {
        const word& substrate = substrates[i];
        const label speciesI = species.find(substrate);
        if (speciesI < 0)
        {
            FatalIOErrorInFunction(speciesDict)
                << "Reaction " << name_ << " has unknown species "
                << substrate << exit(FatalIOError);
        }
        substrateIndices_[i] = speciesI;

        const dictionary& term = speciesDict.subDict(substrate);
        const word form(term.get<word>("form"));
        if (form == "firstOrder")
        {
            forms_[i] = firstOrder;
            ++nFirstOrder;
            if (term.found("K"))
            {
                FatalIOErrorInFunction(term)
                    << "Reaction " << name_ << ", species " << substrate
                    << ": K is only allowed for form monod"
                    << exit(FatalIOError);
            }
        }
        else if (form == "monod")
        {
            forms_[i] = monod;
            K_[i] = term.get<scalar>("K");
            if (!std::isfinite(K_[i]) || K_[i] <= 0)
            {
                FatalIOErrorInFunction(term)
                    << "Reaction " << name_ << ", species " << substrate
                    << ": K must be finite and positive (mol/m3)"
                    << exit(FatalIOError);
            }
        }
        else
        {
            FatalIOErrorInFunction(term)
                << "Reaction " << name_ << ", species " << substrate
                << ": unknown form " << form << "; expected firstOrder or monod"
                << exit(FatalIOError);
        }

        if (term.found("C_threshold"))
        {
            FatalIOErrorInFunction(term)
                << "Reaction " << name_ << ", species " << substrate
                << ": use lowercase c_threshold instead of C_threshold"
                << exit(FatalIOError);
        }
        cThreshold_[i] = term.lookupOrDefault<scalar>("c_threshold", 0.0);
        if (!std::isfinite(cThreshold_[i]) || cThreshold_[i] < 0)
        {
            FatalIOErrorInFunction(term)
                << "Reaction " << name_ << ", species " << substrate
                << ": c_threshold must be finite and non-negative (mol/m3)"
                << exit(FatalIOError);
        }
    }

    // X*value has units mol/(m3 s) for qMax, or 1/s for k1.
    // Hence qMax permits no dimensional factors, and k1 requires exactly one.
    const label expectedFirstOrder = rateBasis == "firstOrderRateConstant" ? 1 : 0;
    if (nFirstOrder != expectedFirstOrder)
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << name_ << ": rateBasis " << rateBasis
            << " requires " << expectedFirstOrder << " firstOrder species term(s), "
            << "but found " << nFirstOrder
            << ". All remaining species terms must use form monod."
            << exit(FatalIOError);
    }
}

scalar microbialMonod::kineticRate
(
    const label celli,
    const scalarField& concentrations,
    const scalarField&
) const
{
    const scalar localX = filmIndicator_ && (*filmIndicator_)[celli] > 0.5
        ? Xfilm_ : X_;
    scalar rate = value_*localX;

    forAll(substrateIndices_, i)
    {
        const scalar ci = concentrations[substrateIndices_[i]];
        if (ci <= cThreshold_[i])
        {
            return 0.0;
        }

        const scalar available = ci - cThreshold_[i];
        if (forms_[i] == firstOrder)
        {
            rate *= available;
        }
        else
        {
            // The denominator uses the unshifted concentration.
            rate *= available/(ci + K_[i]);
        }
    }

    return rate;
}

scalar microbialMonod::implicitConsumptionCoefficient
(
    const label celli,
    const label speciesI,
    const scalarField& concentrations,
    const scalarField& nu
) const
{
    if (!semiImplicit_ || nu[speciesI] >= 0.0) return 0.0;

    // Only a substrate with its own concentration factor can be made
    // implicit this way. Non-substrate reactants retain explicit kinetics.
    label target = -1;
    forAll(substrateIndices_, j)
        if (substrateIndices_[j] == speciesI) target = j;
    if (target < 0) return 0.0;

    const scalar cSelf = concentrations[speciesI];
    if (cSelf <= cThreshold_[target]) return 0.0;

    const scalar localX = filmIndicator_ && (*filmIndicator_)[celli] > 0.5
        ? Xfilm_ : X_;
    scalar coeff = -nu[speciesI]*value_*localX;

    forAll(substrateIndices_, j)
    {
        const scalar cj = concentrations[substrateIndices_[j]];
        if (cj <= cThreshold_[j]) return 0.0;
        if (j == target)
        {
            // r = coeff * max(c_self - threshold, 0).
            // This form avoids dividing by tiny available concentrations.
            if (forms_[j] == monod) coeff /= (cj + K_[j]);
        }
        else
        {
            const scalar available = cj - cThreshold_[j];
            if (forms_[j] == firstOrder) coeff *= available;
            else coeff *= available/(cj + K_[j]);
        }
    }
    return coeff;
}

} // End namespace Foam

