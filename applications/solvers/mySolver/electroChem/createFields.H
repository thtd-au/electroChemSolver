#include <cmath>

#include "createRDeltaT.H"

Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"


label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell(p, pimple.dict(), pRefCell, pRefValue);
mesh.setFluxRequired(p.name());


singlePhaseTransportModel laminarTransport(U, phi);

autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, laminarTransport)
);

//
// ############################################ read constant dictionaries ############################################
//

Info<< "Reading reactions dictionary\n" << endl;

IOdictionary reactions
(
    IOobject
    (
        "reactions",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

Info<< "Reading electroChemistry dictionary\n" << endl;

IOdictionary electroChemistry
(
    IOobject
    (
        "electroChemistry",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

const dictionary& molarMassDict = reactions.subDict("molarMass");

dimensionSet dimVoltage(1, 2, -3, 0, 0, -1, 0);
dimensionSet dimCurrentDensity(0, -2, 0, 0, 0, 1, 0);
dimensionSet dimConductivity(-1, -3, 3, 0, 0, 2, 0);
dimensionSet dimPermittivity(-1, -3, 4, 0, 0, 2, 0);

dimensionedScalar T
(
    "temperature",
    dimTemperature,
    electroChemistry.get<scalar>("temperature")
);

dimensionedScalar Rgas
(
    "R",
    dimensionSet(1, 2, -2, -1, -1, 0, 0),
    8.31446261815324
);

dimensionedScalar Fdim
(
    "FaradayConstant",
    dimensionSet(0, 0, 1, 0, -1, 1, 0),
    electroChemistry.get<scalar>("FaradayConstant")
);

dimensionedScalar epsilon
(
    "permittivity",
    dimPermittivity,
    electroChemistry
);

if (!std::isfinite(T.value()) || T.value() <= SMALL)
{
    FatalIOErrorInFunction(electroChemistry)
        << "temperature must be positive"
        << exit(FatalIOError);
}

if (!std::isfinite(Fdim.value()) || Fdim.value() <= SMALL)
{
    FatalIOErrorInFunction(electroChemistry)
        << "FaradayConstant must be positive"
        << exit(FatalIOError);
}

if (!std::isfinite(epsilon.value()) || epsilon.value() <= SMALL)
{
    FatalIOErrorInFunction(electroChemistry)
        << "permittivity must be positive"
        << exit(FatalIOError);
}

Info<< "Reading transportProperties dictionary\n" << endl;

const dimensionedScalar rho
(
    "rho",
    dimDensity,
    laminarTransport
);

//
// ############################################ read controlDict ############################################
//

const dictionary& controlDict = runTime.controlDict();

// Profiling controls: optional and independently disabled by default.
// Profiling files and summaries are separate from the Picard convergence log.
Switch profilingPrint(false);
word profilingLogMode("false"); // false | minimal | full
word picardLogMode("false");    // false | writeInterval | every | positive time interval
scalar picardLogInterval = -1; // simulation seconds; positive enables timed logging

if (controlDict.found("profiling"))
{
    const dictionary& d = controlDict.subDict("profiling");
    profilingPrint = d.getOrDefault<Switch>("print", false);
    profilingLogMode = d.getOrDefault<word>("log", "false");
    // Compatibility with the previous profiling/log boolean syntax.
    if (profilingLogMode == "true") profilingLogMode = "full";
    if (profilingLogMode != "false" && profilingLogMode != "minimal"
     && profilingLogMode != "full")
    {
        FatalIOErrorInFunction(d)
            << "profiling/log must be false, minimal, or full"
            << exit(FatalIOError);
    }
}

// A numeric entry is a fixed interval in simulation time. Read a token
// instead of a word so OpenFOAM accepts entries such as `picardLog 1e-3;`.
if (controlDict.found("picardLog"))
{
    const token logSetting(controlDict.lookup("picardLog"));
    if (logSetting.isNumber())
    {
        picardLogInterval = logSetting.number();
        if (!std::isfinite(picardLogInterval) || picardLogInterval <= 0)
        {
            FatalIOErrorInFunction(controlDict)
                << "numeric picardLog interval must be positive and finite"
                << exit(FatalIOError);
        }
        picardLogMode = "interval";
    }
    else if (logSetting.isWord())
    {
        picardLogMode = logSetting.wordToken();
    }
    else
    {
        FatalIOErrorInFunction(controlDict)
            << "picardLog must be false, writeInterval, every, "
            << "or a positive numeric time interval"
            << exit(FatalIOError);
    }
}
// Preserve old picardLog true as the normal field-write cadence.
if (picardLogMode == "true") picardLogMode = "writeInterval";
if (picardLogMode != "false" && picardLogMode != "writeInterval"
 && picardLogMode != "every" && picardLogMode != "interval")
{
    FatalIOErrorInFunction(controlDict)
        << "picardLog must be false, writeInterval, every, "
        << "or a positive numeric time interval"
        << exit(FatalIOError);
}

// Species control
Switch printCFields(false);
Switch printCFieldsBeforeClipping(false);
Switch writeSourceFields(false);
Switch printYFields(false);
Switch writeYFields(false);

if (controlDict.found("species"))
{
    const dictionary& speciesControlDict =
        controlDict.subDict("species");

    if (speciesControlDict.found("c"))
    {
        const dictionary& cControlDict = speciesControlDict.subDict("c");

        printCFields = cControlDict.getOrDefault<Switch>("print", false);

        printCFieldsBeforeClipping = cControlDict.getOrDefault<Switch>("printBeforeClipping",false);

        writeSourceFields = cControlDict.getOrDefault<Switch>("writeSources", false);
    }

    if (speciesControlDict.found("Y"))
    {
        const dictionary& YControlDict = speciesControlDict.subDict("Y");

        printYFields = YControlDict.getOrDefault<Switch>("print", false);

        writeYFields = YControlDict.getOrDefault<Switch>("write", false);
    }
}

// Potential controls
Switch printPhiE(false);
Switch printKappa(false);
boolList printJDiffDirections(3, false);
bool printJDiff = false;
boolList printGradPhiEDirections(3, false);
bool printGradPhiE = false;

Switch writePhiE(false);
Switch writeKappa(false);
Switch writeJDiff(false);
Switch writeGradPhiE(false);
Switch writeE(false);
Switch writeRelE(false);

if (controlDict.found("potential"))
{
    const dictionary& potentialControlDict =
        controlDict.subDict("potential");

    if (potentialControlDict.found("print"))
    {
        const dictionary& d = potentialControlDict.subDict("print");

        printPhiE     = d.getOrDefault<Switch>("phiE", false);
        printKappa    = d.getOrDefault<Switch>("kappa", false);
        printJDiffDirections = potentialPrintDirections(d, "jDiff");
        printGradPhiEDirections = potentialPrintDirections(d, "gradPhiE");
        forAll(printJDiffDirections, cmpt)
        {
            printJDiff = printJDiff || printJDiffDirections[cmpt];
            printGradPhiE = printGradPhiE || printGradPhiEDirections[cmpt];
        }
    }

    if (potentialControlDict.found("write"))
    {
        const dictionary& d = potentialControlDict.subDict("write");

        writePhiE     = d.getOrDefault<Switch>("phiE", false);
        writeKappa    = d.getOrDefault<Switch>("kappa", false);
        writeJDiff    = d.getOrDefault<Switch>("jDiff", false);
        writeGradPhiE = d.getOrDefault<Switch>("gradPhiE", false);
        writeE = d.getOrDefault<Switch>("E", false);
        writeRelE = d.getOrDefault<Switch>("relE", false);
    }
}

// pH controls
const bool pHConfigured = controlDict.found("pH");

Switch printPH(false);
Switch writePH(false);

if (pHConfigured)
{
    const dictionary& pHDict =
        controlDict.subDict("pH");

    printPH = pHDict.getOrDefault<Switch>("print",false);
    
    writePH = pHDict.getOrDefault<Switch>("write",false);
}

const bool pHActive =
    pHConfigured && (printPH || writePH);


// Diagnostics controls

scalar diagLogInterval(1.0);

Switch diagTransportPrint(false);
Switch diagTransportLog(false);
wordList diagTransportSpecies(0);

Switch diagConservationPrint(false);
Switch diagConservationLog(false);
word diagConservationMode("residuals"); // residuals | breakdown
wordList diagFlowPatches(0);
wordList diagElectrodePatches(0);

Switch diagSatLog(false);
Switch diagSatPrintSi(false);
Switch diagSatPrintSTot(false);
Switch diagSatPrintPEqi(false);
Switch diagSatPrintPEqTot(false);

Switch diagSatWriteSi(false);
Switch diagSatWriteSTot(false);
Switch diagSatWritePEqi(false);
Switch diagSatWritePEqTot(false);

Switch diagInertClosurePrint(false);

Switch diagDebyePrint(false);
Switch diagDebyeLog(false);
label diagDebyeDirection(1);
scalar diagDebyeMinIonicSum(0.0);
Switch diagDebyeWriteIonicSum(false);
Switch diagDebyeWriteLambda(false);
Switch diagDebyeWriteE(false);

if (controlDict.found("diagnostics"))
{
    const dictionary& diagDict = controlDict.subDict("diagnostics");

    diagLogInterval =
        diagDict.getOrDefault<scalar>("logInterval", diagLogInterval);

    if (diagLogInterval <= SMALL)
    {
        FatalIOErrorInFunction(diagDict)
            << "diagnostics/logInterval must be positive"
            << exit(FatalIOError);
    }

    if (diagDict.found("transport"))
    {
        const dictionary& d = diagDict.subDict("transport");

        diagTransportPrint = d.getOrDefault<Switch>("print", false);
        diagTransportLog   = d.getOrDefault<Switch>("log", false);
        if (d.found("reactionMode"))
        {
            WarningInFunction
                << "diagnostics/transport/reactionMode is obsolete and ignored. "
                << "Transport diagnostics report the total transported reaction source. "
                << "Remove reactionMode from controlDict." << nl;
        }

        if (d.found("species"))
        {
            diagTransportSpecies = wordList(d.lookup("species"));
        }
    }

    if (diagDict.found("conservation"))
    {
        const dictionary& d =
            diagDict.subDict("conservation");

        diagConservationPrint =
            d.getOrDefault<Switch>("print", false);

        diagConservationLog =
            d.getOrDefault<Switch>("log", false);

        diagConservationMode =
            d.getOrDefault<word>("mode", word("residuals"));

        if
        (
            diagConservationMode != "residuals"
         && diagConservationMode != "breakdown"
        )
        {
            FatalIOErrorInFunction(d)
                << "diagnostics/conservation/mode must be "
                << "residuals or breakdown"
                << exit(FatalIOError);
        }

        if (d.found("flowPatches"))
        {
            diagFlowPatches =
                wordList(d.lookup("flowPatches"));
        }

        if (d.found("electrodePatches"))
        {
            diagElectrodePatches =
                wordList(d.lookup("electrodePatches"));
        }
    }

    if (diagDict.found("saturation"))
    {
        const dictionary& d = diagDict.subDict("saturation");

        diagSatLog = d.getOrDefault<Switch>("log", false);

        if (d.found("print"))
        {
            const dictionary& p = d.subDict("print");

            diagSatPrintSi     = p.getOrDefault<Switch>("Si", false);
            diagSatPrintSTot   = p.getOrDefault<Switch>("STot", false);
            diagSatPrintPEqi   = p.getOrDefault<Switch>("pEqi", false);
            diagSatPrintPEqTot = p.getOrDefault<Switch>("pEqTot", false);
        }

        if (d.found("write"))
        {
            const dictionary& w = d.subDict("write");

            diagSatWriteSi     = w.getOrDefault<Switch>("Si", false);
            diagSatWriteSTot   = w.getOrDefault<Switch>("STot", false);
            diagSatWritePEqi   = w.getOrDefault<Switch>("pEqi", false);
            diagSatWritePEqTot = w.getOrDefault<Switch>("pEqTot", false);
        }
    }

    if (diagDict.found("inertClosure"))
    {
        const dictionary& d =
            diagDict.subDict("inertClosure");

        diagInertClosurePrint =
            d.getOrDefault<Switch>("print", false);
    }

    if (diagDict.found("DebyeNumber"))
    {
        const dictionary& d =
            diagDict.subDict("DebyeNumber");

        diagDebyePrint =
            d.getOrDefault<Switch>("print", false);

        diagDebyeLog =
            d.getOrDefault<Switch>("log", false);

        diagDebyeDirection =
            d.getOrDefault<label>("direction", 1);

        if
        (
            diagDebyeDirection < 0
        || diagDebyeDirection > 2
        )
        {
            FatalIOErrorInFunction(d)
                << "diagnostics/DebyeNumber/direction must be "
                << "0 for x, 1 for y, or 2 for z"
                << exit(FatalIOError);
        }

        if (d.found("write"))
        {
            const dictionary& wd =
                d.subDict("write");

            diagDebyeWriteIonicSum =
                wd.getOrDefault<Switch>
                (
                    "ionicSum",
                    false
                );

            diagDebyeWriteLambda =
                wd.getOrDefault<Switch>
                (
                    "lambda_D",
                    false
                );

            diagDebyeWriteE =
                wd.getOrDefault<Switch>
                (
                    "E_D",
                    false
                );
        }
        
        diagDebyeMinIonicSum =
            d.getOrDefault<scalar>
            (
                "minIonicSum",
                0.0
            );

        if (diagDebyeMinIonicSum < 0.0)
        {
            FatalIOErrorInFunction(d)
                << "diagnostics/DebyeNumber/minIonicSum must be non-negative"
                << exit(FatalIOError);
        }
    }
}

const bool diagTransportActive =
    diagTransportPrint || diagTransportLog;

const bool diagConservationActive =
    diagConservationPrint || diagConservationLog;

// postProcess.H includes createFields without the normal diagnostic call sites.
(void)diagTransportActive;
(void)diagConservationActive;

const bool diagSaturationActive =
    diagSatLog
 || diagSatPrintSi
 || diagSatPrintSTot
 || diagSatPrintPEqi
 || diagSatPrintPEqTot
 || diagSatWriteSi
 || diagSatWriteSTot
 || diagSatWritePEqi
 || diagSatWritePEqTot;

bool diagDebyeActive =
    diagDebyePrint
 || diagDebyeWriteIonicSum
 || diagDebyeLog
 || diagDebyeWriteLambda
 || diagDebyeWriteE;



//
// ############################################ create species fields ############################################
//

wordList species(reactions.lookup("species"));
word inertSpecie(reactions.lookup("inertSpecie"));
label inertIndex = species.find(inertSpecie);

if (inertIndex < 0)
{
    FatalIOErrorInFunction(reactions)
        << "inertSpecie " << inertSpecie
        << " is not listed in species." << nl
        << "Available species are: " << species
        << exit(FatalIOError);
}

if (reactions.found("chargeNumber"))
{
    const dictionary& zDict = reactions.subDict("chargeNumber");
    const scalar zInert = zDict.getOrDefault<scalar>(inertSpecie, 0.0);

    if (mag(zInert) > SMALL)
    {
        FatalIOErrorInFunction(reactions)
            << "Charged inert species are not supported by the "
            << "current mass-fraction closure." << nl
            << "inertSpecie " << inertSpecie
            << " has charge number " << zInert << '.' << nl
            << "Choose an electrically neutral inert species."
            << exit(FatalIOError);
    }
}

// Fixed species charge numbers are shared by the species transport sweeps.
// Reading the reaction dictionary once avoids lookups in every Picard sweep.
scalarList transportChargeNumbers(species.size(), 0.0);
if (reactions.found("chargeNumber"))
{
    const dictionary& transportChargeDict = reactions.subDict("chargeNumber");
    forAll(species, i)
    {
        transportChargeNumbers[i] =
            transportChargeDict.getOrDefault<scalar>(species[i], 0.0);
    }
}

PtrList<volScalarField> c(species.size());
PtrList<volScalarField> Y(species.size());
PtrList<volScalarField> Rc(species.size());
// Snapshots from the source used in the final accepted transport sweep.
List<scalarField> RcKinetic(species.size());
List<scalarField> RcEquilibrium(species.size());


forAll(species, i)
{

    const word& specieName = species[i];

    dimensionedScalar Mi
    (
        "M_" + specieName,
        dimMass/dimMoles,
        molarMassDict.get<scalar>(specieName)
    );

    Info<< "Reading species field c_" << species[i] << endl;

    c.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "c_" + species[i],
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        )
    );

    Y.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "Y_" + species[i],
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                writeYFields
                ? IOobject::AUTO_WRITE
                : IOobject::NO_WRITE
            ),
            c[i]*Mi/rho
        )
    );

    Rc.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "Rc_" + specieName,
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                writeSourceFields 
                ? IOobject::AUTO_WRITE 
                : IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimMoles/dimVolume/dimTime, 0.0)
        )
    );


}
// All dependencies now exist. Balance prescribed inlet patches before
// initial constraint evaluation; this does not project internal concentrations.
forAll(c, i)
{
    forAll(c[i].boundaryField(), patchi)
    {
        if (c[i].boundaryField()[patchi].type() == "chargeBalancedConcentration")
            c[i].boundaryFieldRef()[patchi].evaluate();
    }
}

// Reaction chemistry is constructed only after all concentration fields exist.
// reactionManager owns reaction definitions/stoichiometry/model instances, while
// the physical concentration fields remain owned by createFields/the solver.
// Shared, registered effective properties. Construct before reaction/current/potential managers.
// No explicit porosity: coefficients and biomass are per total cell volume.
const word biofilmIndicatorName("biofilmIndicator");
volScalarField biofilmIndicator
(
    IOobject(biofilmIndicatorName, runTime.timeName(), mesh,
        IOobject::NO_READ, IOobject::NO_WRITE),
    mesh, dimensionedScalar("zero", dimless, 0.0)
);

IOdictionary biofilmProperties
(
    IOobject("biofilmProperties", runTime.constant(), mesh,
        IOobject::READ_IF_PRESENT, IOobject::NO_WRITE)
);
const dictionary* filmDict = biofilmProperties.found("biofilm")
    ? &biofilmProperties.subDict("biofilm") : nullptr;
const bool biofilmActive = filmDict
    && filmDict->getOrDefault<Switch>("active", false);
const dictionary* filmDiffDict = nullptr;
scalar filmScaling = 1.0;
if (biofilmActive)
{
    const word zoneName(filmDict->get<word>("cellZone"));
    const label zonei = mesh.cellZones().findZoneID(zoneName);
    if (zonei < 0)
    {
        FatalErrorInFunction << "Biofilm cellZone '" << zoneName
            << "' not found; run topoSet before starting/decomposing"
            << exit(FatalError);
    }
    const labelList& cells = mesh.cellZones()[zonei];
    forAll(cells, i) biofilmIndicator[cells[i]] = 1.0;
    filmDiffDict = &filmDict->subDict("diffusivity");
    filmScaling = filmDiffDict->getOrDefault<scalar>("scalingFactor", 1.0);
    if (!std::isfinite(filmScaling) || filmScaling <= 0)
    {
        FatalIOErrorInFunction(*filmDiffDict)
            << "scalingFactor must be finite and positive" << exit(FatalIOError);
    }
    Info<< "Biofilm: zone=" << zoneName << " localCells=" << cells.size() << nl;
}
// Optional one-time ParaView output of the stationary biofilm cell-zone mask.
// Kept in createFields.H so electroChem.C remains unchanged.  NO_WRITE above
// prevents this field from being written at every regular output interval.
const bool writeBiofilmIndicator =
    controlDict.found("biofilm")
    && controlDict.subDict("biofilm").getOrDefault<Switch>
    (
        "writeIndicator", false
    );

if (writeBiofilmIndicator && runTime.value() == 0.0)
{
    Info<< "Writing stationary biofilmIndicator at time 0" << nl;
    biofilmIndicator.write();
}

PtrList<volScalarField> effectiveDiffusivities(species.size());
const dictionary& bulkDiffDict = reactions.subDict("diffusivity");
forAll(species, i)
{
    const scalar bulk = bulkDiffDict.get<scalar>(species[i]);
    scalar film = bulk*filmScaling;
    if (biofilmActive && filmDiffDict->found("species"))
    {
        const dictionary& overrides = filmDiffDict->subDict("species");
        film = overrides.getOrDefault<scalar>(species[i], film);
    }
    if (!std::isfinite(bulk) || bulk <= 0 || !std::isfinite(film) || film <= 0)
    {
        FatalErrorInFunction << "Invalid diffusivity for " << species[i]
            << ": bulk=" << bulk << " film=" << film << exit(FatalError);
    }
    effectiveDiffusivities.set(i, new volScalarField
    (
        IOobject("D_eff_" + species[i], runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE),
        mesh, dimensionedScalar("D", dimArea/dimTime, bulk)
    ));
    volScalarField& D = effectiveDiffusivities[i];
    if (biofilmActive)
    {
        forAll(D, celli)
            if (biofilmIndicator[celli] > 0.5) D[celli] = film;
        // Physical boundary faces inherit their adjacent cell diffusivity.
        forAll(D.boundaryField(), patchi)
        {
            fvPatchScalarField& dp = D.boundaryFieldRef()[patchi];
            const labelUList& faceCells = mesh.boundary()[patchi].faceCells();
            forAll(dp, facei) dp[facei] = D[faceCells[facei]];
        }
    }
    Info<< "Effective diffusivity " << species[i]
        << ": bulk=" << bulk << " film=" << (biofilmActive ? film : bulk) << nl;
}

reactionManager reactionMgr(mesh, reactions, species, c, inertIndex);

// Initial species inventories used by conservation diagnostics.
// Store these before the first time step so the conservation balance
// is anchored to the actual case initial condition.
scalarList initialSpeciesInventory(c.size(), 0.0);

forAll(c, i)
{
    initialSpeciesInventory[i] =
        gSum(c[i].primitiveField()*mesh.V());
}

// Optional pH field
label HplusIndex = -1;

if (pHActive)
{
    HplusIndex = species.find("Hplus");

    if (HplusIndex < 0)
    {
        FatalIOErrorInFunction(reactions)
            << "pH calculation is enabled, but species Hplus "
            << "is not listed in species." << nl
            << "Available species are: " << species
            << exit(FatalIOError);
    }
}

autoPtr<volScalarField> pHPtr;

if (pHActive)
{
    pHPtr.reset
    (
        new volScalarField
        (
            IOobject
            (
                "pH",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                writePH
              ? IOobject::AUTO_WRITE
              : IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar
            (
                "pH",
                dimless,
                0.0
            )
        )
    );
}

//
// ############################################ PotentialReaction potential ############################################
//

if (!electroChemistry.found("potential"))
{
    FatalIOErrorInFunction(electroChemistry)
        << "Missing required potential dictionary in constant/electroChemistry"
        << exit(FatalIOError);
}

const bool potentialActive =
    electroChemistry.subDict("potential").get<word>("model") != "none";

Info<< "Potential model: "
    << electroChemistry.subDict("potential").get<word>("model") << nl;

volScalarField phiE
(
    IOobject
    (
        "phiE",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        writePhiE ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh
);

// One-time, processor-local validation of the disk-loaded potential.  No
// boundary evaluate() or MPI collectives: do not change startup ordering.
// A generous magnitude guard also catches finite garbage (e.g. 1e+232 V).
// Override via controlDict/maxInitialPotentialMagnitude if necessary.
const scalar maxInitialPotentialMagnitude =
    runTime.controlDict().getOrDefault<scalar>
    (
        "maxInitialPotentialMagnitude", 1.0e6
    );
if
(
    !std::isfinite(maxInitialPotentialMagnitude)
 || maxInitialPotentialMagnitude <= 0.0
)
{
    FatalErrorInFunction
        << "maxInitialPotentialMagnitude must be finite and positive"
        << exit(FatalError);
}

const auto checkInitialPhiE = [&](const scalarField& values,
                                  const string& location)
{
    forAll(values, facei)
    {
        if
        (
            !std::isfinite(values[facei])
         || mag(values[facei]) > maxInitialPotentialMagnitude
        )
        {
            FatalErrorInFunction
                << "Invalid initial phiE on processor "
                << Pstream::myProcNo() << ", " << location
                << ", local index " << facei
                << ": " << values[facei] << " V" << nl
                << "Limit: " << maxInitialPotentialMagnitude
                << " V (controlDict/maxInitialPotentialMagnitude)" << nl
                << "Check phiE boundary initialization and input files."
                << exit(FatalError);
        }
    }
};
checkInitialPhiE(phiE.primitiveField(), "internalField");
forAll(phiE.boundaryField(), patchi)
{
    checkInitialPhiE
    (
        phiE.boundaryField()[patchi],
        "patch " + mesh.boundary()[patchi].name()
    );
}

// Register and populate the shared electrode currents before any boundary
// evaluation, including the potential/model none initialization below.
currentManager currentMgr(mesh, electroChemistry, phiE);

if (!potentialActive)
{
    // Preserve patch types and electrode metadata while clearing the field.
    phiE = dimensionedScalar("zero", phiE.dimensions(), 0.0);
    phiE.correctBoundaryConditions();
}

// potentialManager performs runtime selection from electroChemistry/potential/model.
// The selected model owns electroneutrality evaluation and potential correction.
potentialManager potentialMgr
(
    mesh,
    electroChemistry,
    reactions,
    species,
    c,
    phiE,
    T,
    Rgas,
    Fdim
);

// Model compatibility / startup audit. This does not introduce a separate
// flow-only mode: the existing managers remain authoritative for physics.
if (!potentialMgr.active() && currentMgr.requiresPotentialCoupling())
{
    FatalIOErrorInFunction(electroChemistry)
        << "A current model requiring potential coupling cannot be used "
        << "with potential/model none. Use constantCurrent for the "
        << "zero-current / no-potential transport baseline."
        << exit(FatalIOError);
}
Info<< "Physics configuration:" << nl
    << "    current model: "
    << electroChemistry.subDict("current").get<word>("model") << nl
    << "    potential model: "
    << electroChemistry.subDict("potential").get<word>("model") << nl
    << "    transported species: " << species.size() - 1 << nl
    << "    kinetic reactions: " << reactionMgr.nKineticReactions() << nl
    << "    equilibrium reactions: " << reactionMgr.nEquilibriumReactions()
    << nl << endl;


//
// ############################################ diagnostics fields  ############################################
//

// Debye resolution output is restricted to active-potential runs.
if (diagDebyeActive && !potentialMgr.active())
{
    WarningInFunction
        << "DebyeNumber diagnostics requested with potential/model none; "
        << "disabling Debye print, log and field output for this run." << nl;
    diagDebyeActive = false;
    diagDebyePrint = false;
    diagDebyeLog = false;
    diagDebyeWriteIonicSum = false;
    diagDebyeWriteLambda = false;
    diagDebyeWriteE = false;
}

// Canonical electroneutrality fields: same residual and scale as potentialMgr.
volScalarField E
(
    IOobject("E", runTime.timeName(), mesh, IOobject::NO_READ,
        writeE ? IOobject::AUTO_WRITE : IOobject::NO_WRITE),
    mesh, dimensionedScalar("zero", dimMoles/dimVolume, 0.0)
);
volScalarField relE
(
    IOobject("relE", runTime.timeName(), mesh, IOobject::NO_READ,
        writeRelE ? IOobject::AUTO_WRITE : IOobject::NO_WRITE),
    mesh, dimensionedScalar("zero", dimless, 0.0)
);
volVectorField gradPhiE
(
    IOobject("gradPhiE", runTime.timeName(), mesh, IOobject::NO_READ,
        writeGradPhiE ? IOobject::AUTO_WRITE : IOobject::NO_WRITE),
    mesh, dimensionedVector("zero", dimVoltage/dimLength, vector::zero)
);
volScalarField kappaOutput
(
    IOobject("kappa", runTime.timeName(), mesh, IOobject::NO_READ,
        writeKappa ? IOobject::AUTO_WRITE : IOobject::NO_WRITE),
    mesh, dimensionedScalar("zero", dimensionSet(-1,-3,3,0,0,2,0), 0.0)
);
volVectorField jDiffOutput
(
    IOobject("jDiff", runTime.timeName(), mesh, IOobject::NO_READ,
        writeJDiff ? IOobject::AUTO_WRITE : IOobject::NO_WRITE),
    mesh, dimensionedVector("zero", dimensionSet(0,-2,0,0,0,1,0), vector::zero)
);

volScalarField ionicSumField
(
    IOobject
    (
        "ionicSum",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        diagDebyeWriteIonicSum
        ? IOobject::AUTO_WRITE
        : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar
    (
        "zero",
        dimMoles/dimVolume,
        0.0
    )
);

volScalarField lambdaD
(
    IOobject
    (
        "lambda_D",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        diagDebyeWriteLambda
        ? IOobject::AUTO_WRITE
        : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar
    (
        "lambda_D",
        dimLength,
        0.0
    )
);

volScalarField DebyeNumber
(
    IOobject
    (
        "E_D",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        diagDebyeWriteE
        ? IOobject::AUTO_WRITE
        : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar
    (
        "E_D",
        dimless,
        0.0
    )
);


// Saturation diagnostic fields

dimensionedScalar pAbsRef
(
    "absolutePressureReference",
    dimPressure,
    reactions.getOrDefault<scalar>("absolutePressureReference", 101325.0)
);

dimensionedScalar pSmall
(
    "pSmall",
    dimPressure,
    SMALL
);

volScalarField pEq_tot
(
    IOobject
    (
        "pEq_tot",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        diagSatWritePEqTot ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimPressure, 0.0)
);

volScalarField S_tot
(
    IOobject
    (
        "S_tot",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        diagSatWriteSTot ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

wordList henrySpecies(0);
labelList henrySpeciesIndex(0);
scalarList henryConstants(0);

if (diagSaturationActive)
{
    if (reactions.found("henryConstants") || reactions.found("henryConstant"))
    {
        const dictionary& henryDict =
            reactions.found("henryConstants")
          ? reactions.subDict("henryConstants")
          : reactions.subDict("henryConstant");

        henrySpecies = henryDict.toc();
        henrySpeciesIndex.setSize(henrySpecies.size(), -1);
        henryConstants.setSize(henrySpecies.size(), 0.0);

        forAll(henrySpecies, hi)
        {
            const word& specieName = henrySpecies[hi];
            const label speciei = species.find(specieName);

            if (speciei < 0)
            {
                FatalIOErrorInFunction(reactions)
                    << "Species " << specieName
                    << " is listed in henryConstant but not in species"
                    << exit(FatalIOError);
            }

            const scalar H = henryDict.get<scalar>(specieName);

            if (H <= SMALL)
            {
                FatalIOErrorInFunction(reactions)
                    << "Henry constant for species "
                    << specieName << " must be positive"
                    << exit(FatalIOError);
            }

            henrySpeciesIndex[hi] = speciei;
            henryConstants[hi] = H;
        }
    }
}

PtrList<volScalarField> pEqHenry(henrySpecies.size());
PtrList<volScalarField> saturation(henrySpecies.size());

forAll(henrySpecies, hi)
{
    const label speciei = henrySpeciesIndex[hi];
    const word& specieName = henrySpecies[hi];

    dimensionedScalar Hi
    (
        "H_" + specieName,
        dimMoles/dimVolume/dimPressure,
        henryConstants[hi]
    );

    pEqHenry.set
    (
        hi,
        new volScalarField
        (
            IOobject
            (
                "pEq_" + specieName,
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                diagSatWritePEqi
              ? IOobject::AUTO_WRITE
              : IOobject::NO_WRITE
            ),
            c[speciei]/Hi
        )
    );

    saturation.set
    (
        hi,
        new volScalarField
        (
            IOobject
            (
                "S_" + specieName,
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                diagSatWriteSi
              ? IOobject::AUTO_WRITE
              : IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, 0.0)
        )
    );
}

#include "createMRF.H"
#include "createFvOptions.H"

