#ifndef microbialMonod_H
#define microbialMonod_H

#include "reactionManager.H"

namespace Foam
{

class microbialMonod : public reactionModel
{
protected:
    enum formType { firstOrder, monod };

    labelList substrateIndices_;
    List<formType> forms_;
    scalarList K_;
    scalarList cThreshold_;
    scalar value_; // qMax or k1, selected and dimensionally validated at startup
    scalar X_;
    scalar Xfilm_;
    const scalarField* filmIndicator_;
    bool semiImplicit_;

public:
    TypeName("microbialMonod");

    microbialMonod
    (
        const word& name,
        const dictionary& dict,
        const wordList& species
    );

    categoryType category() const override { return kinetic; }
    void setBiofilmIndicator(const scalarField* indicator) override
    { filmIndicator_ = indicator; }

    scalar implicitConsumptionCoefficient
    (
        const label celli,
        const label speciesI,
        const scalarField& concentrations,
        const scalarField& nu
    ) const override;

    scalar kineticRate
    (
        const label celli,
        const scalarField& concentrations,
        const scalarField& nu
    ) const override;
};

} // End namespace Foam

#endif

