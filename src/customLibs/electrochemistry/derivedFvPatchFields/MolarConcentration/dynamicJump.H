// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef dynamicJump_H
#define dynamicJump_H

#include "fixedJumpFvPatchFields.H"
#include "volFields.H"
#include "surfaceFields.H"

namespace Foam
{

// Uniform, signed concentration offset on each conformal cyclic pair.
// The first owner coordinates all offsets for the current transport assembly.
// No source is added to the transport equation by this class.
class dynamicJump : public fixedJumpFvPatchScalarField
{
    word outletPatch_;
    wordList sourcePatches_;
    scalar minFlowRate_;
    scalar fractionToBoundary_;

    struct jumpPair
    {
        scalar q = 0, sign = 1, lower = 0, upper = 0;
        scalar target = 0, native = 0;
    };

    static bool projectJumps
    (
        List<jumpPair>& pairs, scalar source, scalar threshold,
        scalar& alpha, scalar& exported, bool& low
    );

    void applyProjected
    (
        const volScalarField& c, const surfaceScalarField& phi, label nFaces,
        scalar ownMin, scalar otherMin, scalar Q, scalar volumeSource,
        scalar surfaceSource, scalar target, scalar J, bool lowFlow,
        bool multi, bool first, scalar alpha, scalar exported
    );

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

