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
    // Failure-only output may use an unconverged state. No new evaluation.
    virtual void writeFailureState() const {}

    // Native OpenFOAM face-field output at normal controlDict write times.
    // Uses the last accepted/currently frozen per-face electrode currents.
    void writeElectrodeCurrent() const;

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
    // On failure, write all currently registered fields (even NO_WRITE),
    // plus model-specific state that has no registered field representation.
    void writeFailureSnapshot(const fvMesh& mesh, const word& reason) const;
    void writeElectrodeCurrent() const { model_->writeElectrodeCurrent(); }

    const surfaceScalarField& electrodeCurrentDensity() const
    {
        return model_->electrodeCurrentDensity();
    }
};

} // End namespace Foam

#endif

