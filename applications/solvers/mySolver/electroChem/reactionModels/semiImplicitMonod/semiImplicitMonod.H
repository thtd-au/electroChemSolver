#ifndef semiImplicitMonod_H
#define semiImplicitMonod_H

#include "multiplicativeMonod.H"

namespace Foam
{

// Same configuration and kinetic law as multiplicativeMonod, but a
// substrate's own consuming concentration factor is placed on the
// transport-matrix diagonal instead of being completely frozen.
class semiImplicitMonod : public multiplicativeMonod
{
public:
    TypeName("semiImplicitMonod");

    semiImplicitMonod
    (
        const word& name,
        const dictionary& dict,
        const wordList& species
    ) : multiplicativeMonod(name, dict, species) {}

    scalar implicitConsumptionCoefficient
    (
        const label celli,
        const label speciesI,
        const scalarField& concentrations,
        const scalarField& nu
    ) const override;
};

} // End namespace Foam

#endif

