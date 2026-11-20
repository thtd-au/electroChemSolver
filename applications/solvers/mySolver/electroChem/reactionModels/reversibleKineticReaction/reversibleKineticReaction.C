#include "reversibleKineticReaction.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

namespace Foam
{

defineTypeNameAndDebug(reversibleKineticReaction, 0);
addToRunTimeSelectionTable(reactionModel, reversibleKineticReaction, dictionary);

reversibleKineticReaction::reversibleKineticReaction
(
    const word& name,
    const dictionary& dict,
    const wordList&
)
:
    reactionModel(name),
    kf_(dict.get<scalar>("kf")),
    kb_(dict.get<scalar>("kb")),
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

    if (!std::isfinite(kf_) || !std::isfinite(kb_) || kf_ < 0 || kb_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << name_
            << ": kf and kb must be non-negative"
            << exit(FatalIOError);
    }
}

scalar reversibleKineticReaction::implicitConsumptionCoefficient
(
    const label,
    const label speciesI,
    const scalarField& concentrations,
    const scalarField& nu
) const
{
    if (!semiImplicit_ || nu[speciesI] == 0.0) return 0.0;

    // Frozen positive loss coefficient for this species. A reactant is
    // consumed by the forward reaction; a product by the backward reaction.
    // The species' own power is reduced by one, which also handles a
    // first-order sink exactly when its concentration approaches zero.
    const bool forwardLoss = nu[speciesI] < 0.0;
    const scalar order = mag(nu[speciesI]);
    scalar coeff = order*(forwardLoss ? kf_ : kb_);
    forAll(nu, j)
    {
        const scalar power = forwardLoss ? -nu[j] : nu[j];
        if (power <= 0.0) continue;
        const scalar concentration = concentrations[j];
        if (concentration < 0.0) return 0.0;
        const scalar exponent = power - (j == speciesI ? 1.0 : 0.0);
        if (exponent < 0.0 && concentration <= SMALL) return 0.0;
        coeff *= std::pow(concentration, exponent);
    }
    return coeff;
}

scalar reversibleKineticReaction::kineticRate
(
    const label,
    const scalarField& concentrations,
    const scalarField& nu
) const
{
    scalar forward = kf_;
    scalar backward = kb_;

    forAll(nu, speciesI)
    {
        if (nu[speciesI] < 0)
        {
            forward *= std::pow
            (
                concentrations[speciesI],
                -nu[speciesI]
            );
        }
        else if (nu[speciesI] > 0)
        {
            backward *= std::pow
            (
                concentrations[speciesI],
                nu[speciesI]
            );
        }
    }

    return forward - backward;
}

} // End namespace Foam

