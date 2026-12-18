// SPDX-License-Identifier: GPL-3.0-or-later
#include "fvCFD.H"
#include "timeSelector.H"
#include "PstreamReduceOps.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Write a binary volScalarField from an existing biofilm cellZone. "
        "No simulation, reaction fields, or biofilm activation is required."
    );
    timeSelector::addOptions();
    argList::addOption("zone", "name", "Override biofilmProperties biofilm.cellZone");

    #include "setRootCase.H"
    #include "createTime.H"
    const instantList timeDirs = timeSelector::select0(runTime, args);
    #include "createMesh.H"

    word zoneName;
    if (args.found("zone"))
    {
        zoneName = args.get<word>("zone");
    }
    else
    {
        const IOdictionary properties
        (
            IOobject
            (
                "biofilmProperties", runTime.constant(), mesh,
                IOobject::MUST_READ, IOobject::NO_WRITE, false
            )
        );
        zoneName = properties.subDict("biofilm").get<word>("cellZone");
    }

    forAll(timeDirs, timei)
    {
        runTime.setTime(timeDirs[timei], timei);
        mesh.readUpdate();

        const label zonei = mesh.cellZones().findZoneID(zoneName);
        if (zonei < 0)
        {
            FatalErrorInFunction
                << "Cell zone '" << zoneName << "' not found. "
                << "Run topoSet first. Available zones: "
                << mesh.cellZones().names() << exit(FatalError);
        }

        const labelList& cells = mesh.cellZones()[zonei];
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
        forAll(cells, i)
        {
            indicator[cells[i]] = 1;
            filmVolume += mesh.V()[cells[i]];
        }

        // Copy adjacent cell values to patches for visualization.
        // Cell values are authoritative; no smoothing/interpolation.
        forAll(indicator.boundaryField(), p)
        {
            indicator.boundaryFieldRef()[p] ==
                indicator.boundaryField()[p].patchInternalField();
        }

        label nFilm = cells.size();
        label nTotal = mesh.nCells();
        scalar fluidVolume = sum(mesh.V()).value();
        reduce(nFilm, sumOp<label>());
        reduce(nTotal, sumOp<label>());
        reduce(filmVolume, sumOp<scalar>());
        reduce(fluidVolume, sumOp<scalar>());

        if (!nFilm)
            WarningInFunction << "The selected zone is globally empty." << nl;

        const scalar indicatorMin = gMin(indicator.primitiveField());
        const scalar indicatorMax = gMax(indicator.primitiveField());
        if (!indicator.write())
        {
            FatalErrorInFunction << "Could not write biofilmIndicator"
                << exit(FatalError);
        }

        Info<< "Time = " << runTime.timeName() << nl
            << "Zone: " << zoneName << nl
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
