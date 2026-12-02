#include "currentManager.H"
#include "HashTable.H"
#include "labelList.H"
#include "scalarList.H"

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

void currentModel::writeElectrodeValues(const bool force) const
{
    // Write snapshots of frozen electrode state only; no kinetic/root solves
    // or boundary-condition evaluations take place here. The optional force
    // flag is used by failure snapshots, matching the old current writer.
    const Time& runTime = mesh_.time();
    if (!force && !runTime.writeTime()) return;

    const dictionary& control = runTime.controlDict();
    const dictionary* currentSettings = nullptr;
    const dictionary* potentialSettings = nullptr;
    const char* currentPath = "electrodeValues/current";

    if (control.found("electrodeValues"))
    {
        if (control.found("electrodeCurrent"))
        {
            FatalIOErrorInFunction(control)
                << "Specify either electrodeValues or the legacy "
                << "electrodeCurrent block, not both"
                << exit(FatalIOError);
        }
        const dictionary& settings = control.subDict("electrodeValues");
        if (settings.found("current"))
            currentSettings = &settings.subDict("current");
        if (settings.found("potential"))
            potentialSettings = &settings.subDict("potential");
    }
    else if (control.found("electrodeCurrent"))
    {
        // Existing cases retain exactly their previous current output.
        currentPath = "electrodeCurrent";
        currentSettings = &control.subDict("electrodeCurrent");
    }

    const auto selectedPatchIDs = [&](const dictionary& settings,
        const char* path) -> labelList
    {
        if (!settings.found("electrodePatches"))
        {
            FatalIOErrorInFunction(settings)
                << path << "/electrodePatches is required when write=true. "
                << "Use a list, e.g. (cathode anode)."
                << exit(FatalIOError);
        }
        const wordList patches(settings.lookup("electrodePatches"));
        if (patches.empty())
        {
            FatalIOErrorInFunction(settings)
                << path << "/electrodePatches cannot be empty"
                << exit(FatalIOError);
        }
        labelList ids(patches.size());
        forAll(patches, i)
        {
            ids[i] = mesh_.boundaryMesh().findPatchID(patches[i]);
            if (ids[i] < 0)
            {
                FatalIOErrorInFunction(settings)
                    << "Unknown electrode patch '" << patches[i] << "' in "
                    << path << ". Available patches: "
                    << mesh_.boundaryMesh().names()
                    << exit(FatalIOError);
            }
        }
        return ids;
    };

    // Validate *both* requested outputs before writing either one, avoiding
    // partially written timestep data on an invalid dictionary.
    bool writeCurrent = false;
    bool integrated = false;
    labelList currentPatches;
    if (currentSettings)
    {
        const dictionary& settings = *currentSettings;
        writeCurrent = settings.getOrDefault<Switch>("write", false);
        if (writeCurrent)
        {
            const word mode
            (
                settings.getOrDefault<word>("output", "currentDensity")
            );
            if (mode != "currentDensity" && mode != "current")
            {
                FatalIOErrorInFunction(settings)
                    << currentPath << "/output must be currentDensity or "
                    << "current, found " << mode << exit(FatalIOError);
            }
            integrated = (mode == "current");
            currentPatches = selectedPatchIDs(settings, currentPath);
        }
    }

    bool writePotential = false;
    labelList potentialPatches;
    scalarList metalPotentials;
    if (potentialSettings)
    {
        const dictionary& settings = *potentialSettings;
        writePotential = settings.getOrDefault<Switch>("write", false);
        if (writePotential)
        {
            potentialPatches = selectedPatchIDs
            (
                settings, "electrodeValues/potential"
            );
            metalPotentials.setSize(potentialPatches.size());
            forAll(potentialPatches, i)
            {
                if (!electrodePotential(potentialPatches[i], metalPotentials[i]))
                {
                    FatalIOErrorInFunction(settings)
                        << "No metal electrode potential (phiS) is available "
                        << "for patch '"
                        << mesh_.boundaryMesh()[potentialPatches[i]].name()
                        << "'. electrodeValues/potential requires a configured "
                        << "ButlerVolmer or concentrationButlerVolmer "
                        << "electrode patch; constantCurrent does not solve phiS."
                        << exit(FatalIOError);
                }
            }
        }
    }

    if (writeCurrent)
    {
        // surfaceScalarField preserves the boundary topology and MPI face
        // ordering. 'current' is signed outward j_n [A/m2] * area [m2].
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

        forAll(currentPatches, i)
        {
            const label patchi = currentPatches[i];
            const fvsPatchScalarField& jn =
                electrodeCurrentDensity_.boundaryField()[patchi];
            fvsPatchScalarField& selected = output.boundaryFieldRef()[patchi];
            if (integrated)
            {
                const scalarField& areas =
                    mesh_.magSf().boundaryField()[patchi];
                forAll(selected, facei)
                    selected[facei] = jn[facei]*areas[facei];
            }
            else
            {
                selected = jn;
            }
        }
        output.write();
    }

    if (writePotential)
    {
        // The BV metal potential is uniform across each electrode patch.
        // Other patches/faces remain zero, as for electrodeCurrentDensity.
        surfaceScalarField output
        (
            IOobject
            (
                "electrodePotential", runTime.timeName(), mesh_,
                IOobject::NO_READ, IOobject::NO_WRITE, false
            ),
            mesh_,
            dimensionedScalar("zero", phiE_.dimensions(), 0.0)
        );
        forAll(potentialPatches, i)
        {
            output.boundaryFieldRef()[potentialPatches[i]] =
                metalPotentials[i];
        }
        output.write();
    }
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

// Emergency snapshots follow the same AUTO_WRITE policy as a normal time
// write without accepting an unconverged state or recalculating diagnostics.
// The last BV correction remains available via reportCorrectionHistory().
namespace
{
template<class Field>
void writeRegisteredFailureFields(const fvMesh& mesh)
{
    const HashTable<const Field*> fields(mesh.lookupClass<Field>());
    for
    (
        auto iter = fields.cbegin();
        iter != fields.cend();
        ++iter
    )
    {
        if (iter()->writeOpt() != IOobject::AUTO_WRITE) continue;
        if (!iter()->write())
        {
            WarningInFunction
                << "Could not write failure field " << iter()->name() << nl;
        }
    }
}
} // anonymous namespace

void currentManager::writeFailureSnapshot
(
    const fvMesh& mesh
) const
{
    // Failure field output is intentionally silent; the failure report
    // identifies the species, cell and most recent correction history.
    // Electrode outputs are explicit NO_WRITE snapshots. If requested,
    // include their frozen values on non-scheduled failure times too.
    model_->writeElectrodeValues(true);

    writeRegisteredFailureFields<volScalarField>(mesh);
    writeRegisteredFailureFields<volVectorField>(mesh);
    writeRegisteredFailureFields<volSphericalTensorField>(mesh);
    writeRegisteredFailureFields<volSymmTensorField>(mesh);
    writeRegisteredFailureFields<volTensorField>(mesh);
    writeRegisteredFailureFields<surfaceScalarField>(mesh);
    writeRegisteredFailureFields<surfaceVectorField>(mesh);
    writeRegisteredFailureFields<surfaceSphericalTensorField>(mesh);
    writeRegisteredFailureFields<surfaceSymmTensorField>(mesh);
    writeRegisteredFailureFields<surfaceTensorField>(mesh);
}

} // End namespace Foam

