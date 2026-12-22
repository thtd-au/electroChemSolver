// YEqn.H -- post-convergence mass-fraction/inert closure
//
// Concentrations are the primary electrochemical state.  This file derives
// mass fractions only after joint Picard convergence and reconstructs the
// neutral inert concentration from the remaining mass fraction.  No clipping
// is permitted: an invalid closure is reported instead of silently changing
// the accepted electrochemical state.

volScalarField Yt
(
    IOobject
    (
        "Yt",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

forAll(Y, i)
{
    dimensionedScalar Mi
    (
        "M_" + species[i],
        dimMass/dimMoles,
        molarMassDict.get<scalar>(species[i])
    );

    if (i != inertIndex)
    {
        Y[i] = c[i]*Mi/rho;
        Y[i].correctBoundaryConditions();
        // Derived Y is output/closure only. Preserve the concentration's
        // actual patch values instead of re-applying ordinary cyclic Y.
        if (!commonJumpOwners.empty())
        {
            forAll(Y[i].boundaryField(), p)
            {
                if (isA<fixedJumpFvPatchScalarField>(c[i].boundaryField()[p]))
                    Y[i].boundaryFieldRef()[p] ==
                        (c[i].boundaryField()[p]*Mi.value()/rho.value());
            }
        }

        const scalar minYi = gMin(Y[i].primitiveField());
        if (minYi < 0.0)
        {
            currentMgr.writeFailureSnapshot(mesh);
            FatalErrorInFunction
                << "Negative derived mass fraction for " << species[i]
                << ": min(Y)=" << minYi << nl
                << "PotentialReaction does not clip derived mass fractions."
                << exit(FatalError);
        }

        Yt += Y[i];
    }
}

if (inertIndex >= 0)
{
    Y[inertIndex] = scalar(1) - Yt;
    Y[inertIndex].correctBoundaryConditions();

    const scalar minYInert = gMin(Y[inertIndex].primitiveField());
    if (minYInert < 0.0)
    {
        currentMgr.writeFailureSnapshot(mesh);
        FatalErrorInFunction
            << "Inert mass-fraction closure is negative for "
            << species[inertIndex] << ": min(Y_inert)=" << minYInert << nl
            << "The non-inert mass fractions exceed unity; the state will not "
            << "be clipped or renormalized."
            << exit(FatalError);
    }
}

// Reconstruct the inert concentration from the accepted mass-fraction closure.
dimensionedScalar Minert
(
    "M_" + species[inertIndex],
    dimMass/dimMoles,
    molarMassDict.get<scalar>(species[inertIndex])
);

c[inertIndex] = rho*Y[inertIndex]/Minert;
forAll(commonJumpOwners, pairi)
{
    const label commonJumpOwner = commonJumpOwners[pairi];
    // Inert is algebraic, not independently transported. Apply the
    // mass-weighted offset to its owner so the translated neighbours also
    // obey sum(M_i*c_i) = rho.
    auto& inertBC = refCast<fixedJumpFvPatchScalarField>
    (
        c[inertIndex].boundaryFieldRef()[commonJumpOwner]
    );
    scalarField J(inertBC.size(), 0.0);
    forAll(c, i)
    {
        if (i == inertIndex || jumpOwners[i].empty()) continue;
        const auto& bc = refCast<const fixedJumpFvPatchScalarField>
        (
            c[i].boundaryField()[commonJumpOwner]
        );
        J -= bc.jump()()*molarMassDict.get<scalar>(species[i])/Minert.value();
    }
    inertBC.setJump(J);
}
c[inertIndex].correctBoundaryConditions();
if (!commonJumpOwners.empty())
{
    forAll(Y[inertIndex].boundaryField(), p)
    {
        if (isA<fixedJumpFvPatchScalarField>(c[inertIndex].boundaryField()[p]))
            Y[inertIndex].boundaryFieldRef()[p] ==
                (c[inertIndex].boundaryField()[p]*Minert.value()/rho.value());
    }
}

