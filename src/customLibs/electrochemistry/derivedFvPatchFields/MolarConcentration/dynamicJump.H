// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef dynamicJump_H
#define dynamicJump_H

#include "fixedJumpFvPatchFields.H"
#include "volFields.H"
#include "surfaceFields.H"

namespace Foam
{

// Uniform, signed concentration offset on one conformal cyclic pair.
// No source is added to the transport equation by this class.
class dynamicJump : public fixedJumpFvPatchScalarField
{
    word outletPatch_;
    wordList sourcePatches_;
    scalar minFlowRate_;
    scalar fractionToBoundary_;

public:
    TypeName("dynamicJump");

    using Base = fixedJumpFvPatchScalarField;

    dynamicJump(const fvPatch&, const DimensionedField<scalar, volMesh>&);
    dynamicJump(const fvPatch&, const DimensionedField<scalar, volMesh>&,
        const dictionary&);
    dynamicJump(const dynamicJump&, const fvPatch&,
        const DimensionedField<scalar, volMesh>&, const fvPatchFieldMapper&);
    dynamicJump(const dynamicJump&);
    dynamicJump(const dynamicJump&, const DimensionedField<scalar, volMesh>&);

    virtual tmp<fvPatchScalarField> clone() const
    {
        return tmp<fvPatchScalarField>(new dynamicJump(*this));
    }
    virtual tmp<fvPatchScalarField> clone
    (
        const DimensionedField<scalar, volMesh>& iF
    ) const
    {
        return tmp<fvPatchScalarField>(new dynamicJump(*this, iF));
    }

    // Refresh only in the explicitly registered species assembly phase.
    // Ordinary patch evaluations must not perform MPI collectives.
    void updateCoeffs() override;

    virtual void write(Ostream&) const;
};

} // namespace Foam
#endif

