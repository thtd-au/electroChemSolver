// SPDX-License-Identifier: GPL-3.0-or-later
#include "fvCFD.H"
#include "timeSelector.H"
#include "PstreamReduceOps.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Write a binary volScalarField from the active biofilm cellZone. "
        "Inactive or absent biofilm configuration writes zeros."
    );
    timeSelector::addOptions();
    argList::addOption("zone", "name", "Explicitly inspect this zone regardless of biofilm activation");

    #include "setRootCase.H"
    #include "createTime.H"
    const instantList timeDirs = timeSelector::select0(runTime, args);
    #include "createMesh.H"

    word zoneName;
    bool active = false;
    if (args.found("zone"))
    {
        zoneName = args.get<word>("zone");
        active = true;
    }
    else
    {
        const IOdictionary properties
        (
            IOobject
            (
                "biofilmProperties", runTime.constant(), mesh,
                IOobject::READ_IF_PRESENT, IOobject::NO_WRITE, false
            )
        );
        const dictionary* filmDict = properties.found("biofilm")
            ? &properties.subDict("biofilm") : nullptr;
        active = filmDict && filmDict->getOrDefault<Switch>("active", false);
        if (active)
        {
            zoneName = filmDict->get<word>("cellZone");
        }
    }

    forAll(timeDirs, timei)
    {
        runTime.setTime(timeDirs[timei], timei);
        mesh.readUpdate();

        const label zonei = active ? mesh.cellZones().findZoneID(zoneName) : -1;
        if (active && zonei < 0)
        {
            FatalErrorInFunction
                << "Cell zone '" << zoneName << "' not found. "
                << "Run topoSet first. Available zones: "
                << mesh.cellZones().names() << exit(FatalError);
        }

        volScalarField indicator
        (
            IOobject
            (
                "biofilmIndicator", runTime.timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE
            ),
            mesh, dimensionedScalar("zero", dimless, 0)
        );

        scalar filmVolume = 0;
        label nFilm = 0;
        if (active)
        {
            const labelList& cells = mesh.cellZones()[zonei];
            nFilm = cells.size();
            forAll(cells, i)
            {
                indicator[cells[i]] = 1;
                filmVolume += mesh.V()[cells[i]];
            }
        }

        // Copy adjacent cell values to patches for visualization.
        // Cell values are authoritative; no smoothing/interpolation.
        forAll(indicator.boundaryField(), p)
        {
            indicator.boundaryFieldRef()[p] ==
                indicator.boundaryField()[p].patchInternalField();
        }

        label nTotal = mesh.nCells();
        scalar fluidVolume = sum(mesh.V()).value();
        reduce(nFilm, sumOp<label>());
        reduce(nTotal, sumOp<label>());
        reduce(filmVolume, sumOp<scalar>());
        reduce(fluidVolume, sumOp<scalar>());

        if (active && !nFilm)
            WarningInFunction << "The selected zone is globally empty." << nl;

        const scalar indicatorMin = gMin(indicator.primitiveField());
        const scalar indicatorMax = gMax(indicator.primitiveField());
        if (!indicator.write())
        {
            FatalErrorInFunction << "Could not write biofilmIndicator"
                << exit(FatalError);
        }

        Info<< "Time = " << runTime.timeName() << nl
            << "Biofilm selection: " << (active ? "active" : "inactive (all zeros)") << nl
            << "Zone: " << (active ? zoneName : word("none")) << nl
            << "Film cells / total cells: " << nFilm << " / " << nTotal << nl
            << "Fluid volume [m3]: " << fluidVolume << nl
            << "Biofilm volume [m3]: " << filmVolume << nl
            << "Biofilm volume fraction: "
            << (fluidVolume > 0 ? filmVolume/fluidVolume : 0) << nl
            << "Indicator min/max: " << indicatorMin << " / " << indicatorMax << nl
            << "Wrote " << indicator.objectPath() << nl << endl;
    }
    Info<< "End" << nl;
    return 0;
}
