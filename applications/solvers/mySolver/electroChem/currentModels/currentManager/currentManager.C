#include "currentManager.H"
#include "HashTable.H"

namespace Foam
{

defineTypeNameAndDebug(currentModel, 0);
defineRunTimeSelectionTable(currentModel, dictionary);

currentModel::currentModel
(
    fvMesh& mesh,
    const dictionary& currentDict,
    const volScalarField& phiE
)
:
    mesh_(mesh),
    currentDict_(currentDict),
    phiE_(phiE),
    electrodeCurrentDensity_
    (
        IOobject
        (
            "electrodeCurrentDensity",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            "zero", dimensionSet(0,-2,0,0,0,1,0), 0.0
        )
    )
{}

void currentModel::writeElectrodeCurrent() const
{
    // This is a snapshot of the stored model face currents, never a new
    // kinetic evaluation or a boundary-condition update.
    const Time& runTime = mesh_.time();
    if (!runTime.writeTime()) return;

    const dictionary& control = runTime.controlDict();
    if (!control.found("electrodeCurrent")) return;
    const dictionary& settings = control.subDict("electrodeCurrent");
    if (!settings.getOrDefault<Switch>("write", false)) return;

    // 'output' is intentional ('outpur' is not a recognized keyword).
    const word mode(settings.getOrDefault<word>("output", "currentDensity"));
    if (mode != "currentDensity" && mode != "current")
    {
        FatalIOErrorInFunction(settings)
            << "electrodeCurrent/output must be currentDensity or current, "
            << "found " << mode << exit(FatalIOError);
    }
    if (!settings.found("electrodePatches"))
    {
        FatalIOErrorInFunction(settings)
            << "electrodeCurrent/electrodePatches is required when write=true. "
            << "Use a list, e.g. (cathode anode)."
            << exit(FatalIOError);
    }
    const wordList patches(settings.lookup("electrodePatches"));
    if (patches.empty())
    {
        FatalIOErrorInFunction(settings)
            << "electrodeCurrent/electrodePatches cannot be empty"
            << exit(FatalIOError);
    }

    // surfaceScalarField is an OpenFOAM-native face field, preserving the
    // exact boundary mesh topology, patch order and face indices.  'current'
    // is signed face current [A] = outward j_n [A/m2] * face area [m2].
    const bool integrated = (mode == "current");
    surfaceScalarField output
    (
        IOobject
        (
            integrated ? "electrodeCurrent" : "electrodeCurrentDensity",
            runTime.timeName(), mesh_,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh_,
        dimensionedScalar
        (
            "zero",
            integrated
                ? electrodeCurrentDensity_.dimensions()*dimArea
                : electrodeCurrentDensity_.dimensions(),
            0.0
        )
    );

    forAll(patches, i)
    {
        const label patchi = mesh_.boundaryMesh().findPatchID(patches[i]);
        if (patchi < 0)
        {
            FatalIOErrorInFunction(settings)
                << "Unknown electrode patch '" << patches[i] << "'. "
                << "Available patches: " << mesh_.boundaryMesh().names()
                << exit(FatalIOError);
        }
        const fvsPatchScalarField& jn =
            electrodeCurrentDensity_.boundaryField()[patchi];
        fvsPatchScalarField& selected = output.boundaryFieldRef()[patchi];
        if (integrated)
        {
            const scalarField& areas = mesh_.magSf().boundaryField()[patchi];
            forAll(selected, facei) selected[facei] = jn[facei]*areas[facei];
        }
        else
        {
            selected = jn;
        }
    }

    // Explicit writing is required: this is an output-only NO_WRITE field.
    // All MPI ranks write their local mesh/patch face ordering normally.
    output.write();
}

autoPtr<currentModel> currentModel::New
(
    fvMesh& mesh,
    const dictionary& electroChemistry,
    const volScalarField& phiE
)
{
    if (!electroChemistry.found("current"))
    {
        FatalIOErrorInFunction(electroChemistry)
            << "Missing required current dictionary in constant/electroChemistry."
            << nl << "Move appliedCurrentDensity from potential to current "
            << "and select model constantCurrent."
            << exit(FatalIOError);
    }

    const dictionary& dict = electroChemistry.subDict("current");
    const word modelType(dict.get<word>("model"));
    auto* ctorPtr = dictionaryConstructorTable(modelType);
    if (!ctorPtr)
    {
        FatalIOErrorInFunction(dict)
            << "Unknown current model " << modelType << nl
            << "Valid current models are: "
            << dictionaryConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    }

    Info<< "Current model: " << modelType << nl;
    return autoPtr<currentModel>(ctorPtr(mesh, dict, phiE));
}

currentManager::currentManager
(
    fvMesh& mesh,
    const dictionary& electroChemistry,
    const volScalarField& phiE
)
:
    model_(currentModel::New(mesh, electroChemistry, phiE))
{}

// Emergency snapshots belong to the current-manager output path because
// it can also export model state (BV phiS) that is not registered on the mesh.
// No solver, boundary condition or accepted-state diagnostic is re-evaluated.
namespace
{
template<class Field>
label writeRegisteredFailureFields(const fvMesh& mesh)
{
    const HashTable<const Field*> fields(mesh.lookupClass<Field>());
    for
    (
        auto iter = fields.cbegin();
        iter != fields.cend();
        ++iter
    )
    {
        if (!iter()->write())
        {
            WarningInFunction
                << "Could not write failure field " << iter()->name() << nl;
        }
    }
    return fields.size();
}
} // anonymous namespace

void currentManager::writeFailureSnapshot
(
    const fvMesh& mesh,
    const word& reason
) const
{
    Info<< "Failure snapshot (" << reason << ") at time "
        << mesh.time().timeName()
        << ": writing registered fields, including NO_WRITE fields" << nl;

    // Export unregistered model state first; the registered mesh fields
    // remain unchanged and are written without the normal output-time gate.
    model_->writeFailureState();

    label count = 0;
    count += writeRegisteredFailureFields<volScalarField>(mesh);
    count += writeRegisteredFailureFields<volVectorField>(mesh);
    count += writeRegisteredFailureFields<volSphericalTensorField>(mesh);
    count += writeRegisteredFailureFields<volSymmTensorField>(mesh);
    count += writeRegisteredFailureFields<volTensorField>(mesh);
    count += writeRegisteredFailureFields<surfaceScalarField>(mesh);
    count += writeRegisteredFailureFields<surfaceVectorField>(mesh);
    count += writeRegisteredFailureFields<surfaceSphericalTensorField>(mesh);
    count += writeRegisteredFailureFields<surfaceSymmTensorField>(mesh);
    count += writeRegisteredFailureFields<surfaceTensorField>(mesh);

    Info<< "Failure snapshot attempted " << count
        << " registered field writes per rank at time "
        << mesh.time().timeName() << nl;
}

} // End namespace Foam

