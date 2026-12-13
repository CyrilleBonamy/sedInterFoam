/*---------------------------------------------------------------------------*\
Copyright (C) 2015 Cyrille Bonamy, Julien Chauchat, Tian-Jian Hsu
                   and contributors

License
    This file is part of SedFOAM.

    SedFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    SedFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with SedFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

Info<< "Calculating field g.h\n" << endl;

volScalarField gh("gh", gravity & mesh.C());
surfaceScalarField ghf("ghf", gravity & mesh.Cf());
#ifdef WITH_WAVES2FOAM
if (waves)
{
    gh = gravity & (mesh.C() - referencePoint);
    ghf = gravity & (mesh.Cf() - referencePoint);
}
#endif

// Read interfacial properties

IOdictionary interfacialProperties
(
    IOobject
    (
        "interfacialProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

// Air-borne sediment (off by default, so that the reference behaviour and the
// CI runs are bit-for-bit unchanged).
//
// A. air-borne detection: a boolean switch (airborneSediment) with a cut-off
//    water fraction gammaAir, and a field airborne = smooth ramp in [0, 1]:
//    0 in the air region, 1 in the water column, with a continuous transfer
//    across the free surface (no hard jump).
// B. carrier-phase effective properties: once the grains are detected as
//    airborne (airborne -> 0), the drag law must feel the properties of the
//    air instead of the water/air mixture. rhof/nuf are already
//    gamma-weighted mixture fields, but in the thin interface band residual
//    water would keep them close to the water values; the airborne-weighting
//    below forces them towards the pure-gas values outside the water column.
Switch airborneSediment
(
    twophaseRASProperties.getOrDefault<Switch>("airborneSediment", false)
);

dimensionedScalar gammaAir
(
    dimensionedScalar::getOrDefault
    (
        "gammaAir",
        twophaseRASProperties,
        dimless,
        1e-3
    )
);

// Upper bound of the airborne ramp: cells with gamma <= gammaAir are pure
// air (airborne -> 0), cells with gamma >= gammaAirUpper belong to the water
// column (airborne -> 1), with a continuous smooth transfer in between.
dimensionedScalar gammaAirUpper
(
    dimensionedScalar::getOrDefault
    (
        "gammaAirUpper",
        twophaseRASProperties,
        dimless,
        1e-2
    )
);

const dimensionedScalar gammaBand
(
    max
    (
        gammaAirUpper - gammaAir,
        dimensionedScalar("gammaBand", dimless, 1e-12)
    )
);

volScalarField airborne
(
    IOobject
    (
        "airborne",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("one", dimless, 1.0)
);

if (airborneSediment)
{
    Info<< "Air-borne sediment closure active: airborne = smoothstep(gamma, "
        << gammaAir.value() << ", " << gammaAirUpper.value() << ")"
        << endl;
}

// Effective carrier-phase properties seen by the drag laws. Equal to the
// mixture fields rhof/nuf when airborneSediment is off (identical values), so
// the reference runs are bit-for-bit unchanged.
volScalarField rhofEff
(
    IOobject
    (
        "rhofEff",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    rhof
);

volScalarField nufEff
(
    IOobject
    (
        "nufEff",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    nuf
);

autoPtr<dragModel> drags = dragModel::New
(
    interfacialProperties,
    phases,
    rhofEff,
    nufEff
);

autoPtr<dragModel> dragf = dragModel::New
(
    interfacialProperties,
    phases,
    rhofEff,
    nufEff
);

word dragPhase("blended");
if (interfacialProperties.found("dragPhase"))
{
    dragPhase = interfacialProperties.get<word>("dragPhase");

    bool validDrag =
        dragPhase == "solid" || dragPhase == "fluid" || dragPhase == "blended";

    if (validDrag == false)
    {
        FatalErrorIn(args.executable())
            << "invalid dragPhase " << dragPhase
            << exit(FatalError);
    }
}


Info << "dragPhase is " << dragPhase << endl;

// Compute fall velocity
#include "calculateUfall.H"
dimensionedScalar Ufall
(
   "Ufall",
   dimensionSet(0, 1, -1, 0, 0, 0, 0),
   max(UfallField).value()
   //max(Uf).value()
);

// Initalize particle pressure model
autoPtr<ppModel> pp = ppModel::New
(
    ppProperties,
    phases,
    phasew
);

// Initalize Kinetic theory
kineticTheoryModel kineticTheory
(
    phases,
    Uf,
    drags
);

// Initialize granular rheology
granularRheologyModel granularRheology
(
    phases,
    rhof,
    nuf,
    ps,
    Dsmall
);

volScalarField lambdaUs
(
    IOobject
    (
        "lambdaUs",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet(1, -1, -1, 0, 0), 0.0)
);

volScalarField K
(
    IOobject
    (
        "K",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    drags->K(mag(Uf-Us))
);

volVectorField gradPs
(
    IOobject
    (
        "gradPs",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimensionSet(0, 1, -2, 0, 0), vector::zero)
);

volVectorField gradPf
(
    IOobject
    (
        "gradPf",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimensionSet(0, 1, -2, 0, 0), vector::zero)
);

volVectorField suss
(
    IOobject
    (
        "suss",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimensionSet(0, 1, -2, 0, 0), vector::zero)
);
volVectorField susf
(
    IOobject
    (
        "susf",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimensionSet(0, 1, -2, 0, 0), vector::zero)
);
volScalarField pff
(
    IOobject
    (
        "pff",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet(1, -1, -2, 0, 0), 0.0)
);

volScalarField SUStilde
(
    IOobject
    (
        "SUStilde",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("one", dimensionSet(0, 0, 0, 0, 0), 1.0)
);

volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p_rgh + rhof*gh
);

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell
(
    p,
    p_rgh,
    mesh.solutionDict().subDict("PIMPLE"),
    pRefCell,
    pRefValue
);
if (p_rgh.needReference())
{
    p += dimensionedScalar
    (
        "p",
        p.dimensions(),
        pRefValue - getRefCellValue(p, pRefCell)
    );
    p_rgh = p - rhof*gh;
}

#ifdef WITH_WAVES2FOAM
relaxationZone relaxing(mesh, Uf, gamma);
#endif
