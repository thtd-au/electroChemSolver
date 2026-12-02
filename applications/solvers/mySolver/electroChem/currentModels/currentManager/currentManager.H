#ifndef currentManager_H
#define currentManager_H

#include "fvMesh.H"
#include "dictionary.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "surfaceFields.H"
#include "volFields.H"

namespace Foam
{

class currentModel
{
protected:
    fvMesh& mesh_;
    const dictionary& currentDict_;
    const volScalarField& phiE_;

    // Registered shared state [A/m2]. Boundary values are j dot n, positive
    // out of the electrolyte. Internal faces are unused and remain zero.
    surfaceScalarField electrodeCurrentDensity_;

public:
    TypeName("currentModel");

    declareRunTimeSelectionTable
    (
        autoPtr, currentModel, dictionary,
        (
            fvMesh& mesh,
            const dictionary& currentDict,
            const volScalarField& phiE
        ),
        (mesh, currentDict, phiE)
    );

    currentModel
    (
        fvMesh& mesh,
        const dictionary& currentDict,
        const volScalarField& phiE
    );
    virtual ~currentModel() = default;

    static autoPtr<currentModel> New
    (
        fvMesh& mesh,
        const dictionary& electroChemistry,
        const volScalarField& phiE
    );

    virtual void correct() = 0;
    virtual bool requiresPotentialCoupling() const { return false; }
    virtual void evaluateConstraint() {}
    virtual bool converged() const { return true; }
    virtual void report() const {}
    // Optional accepted-state output; no electrode kinetics in constantCurrent.
    virtual void writeDiagnostics() {}
    virtual void reportCorrectionHistory() const {}

    // Electrode metal potentials are available only in the BV current models.
    // Returns false if this model has no metal potential for this patch.
    virtual bool electrodePotential(const label, scalar&) const
    {
        return false;
    }

    // Explicit, independently configured native OpenFOAM face-field outputs
    // at controlDict write times, using the last frozen electrode state.
    void writeElectrodeValues(const bool force = false) const;

    const surfaceScalarField& electrodeCurrentDensity() const
    {
        return electrodeCurrentDensity_;
    }
};


class currentManager
{
    autoPtr<currentModel> model_;

public:
    currentManager
    (
        fvMesh& mesh,
        const dictionary& electroChemistry,
        const volScalarField& phiE
    );

    void correct() { model_->correct(); }
    bool requiresPotentialCoupling() const
    {
        return model_->requiresPotentialCoupling();
    }
    void evaluateConstraint() { model_->evaluateConstraint(); }
    bool converged() const { return model_->converged(); }
    void report() const { model_->report(); }
    void writeDiagnostics() { model_->writeDiagnostics(); }
    // On failure, write only normal AUTO_WRITE registered fields.
    void reportCorrectionHistory() const { model_->reportCorrectionHistory(); }
    void writeFailureSnapshot(const fvMesh& mesh) const;
    void writeElectrodeValues() const { model_->writeElectrodeValues(); }

    const surfaceScalarField& electrodeCurrentDensity() const
    {
        return model_->electrodeCurrentDensity();
    }
};

} // End namespace Foam

#endif

