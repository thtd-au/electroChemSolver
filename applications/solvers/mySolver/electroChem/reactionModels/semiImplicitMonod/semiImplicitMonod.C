#include "semiImplicitMonod.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(semiImplicitMonod, 0);
addToRunTimeSelectionTable(reactionModel, semiImplicitMonod, dictionary);

scalar semiImplicitMonod::implicitConsumptionCoefficient
(
    const label celli,
    const label speciesI,
    const scalarField& concentrations,
    const scalarField& nu
) const
{
    if (nu[speciesI] >= 0.0) return 0.0;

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

