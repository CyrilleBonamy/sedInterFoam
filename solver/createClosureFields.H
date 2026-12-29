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

// Minimum contact pressure (a static-friction floor) applied to the emerged
// dry bed in layer C (see callGranularStress.H).  A dry slope at rest is
// held by intergranular friction, but the Johnson-Jackson closure gives
// pff -> 0 at the packing threshold alphasMinFriction: the loosely-packed
// cells of a dry surface (alphas just above the threshold) then have no
// static support and drain down the slope, pile up at its toe and compact
// the deep column past alphasMax (pff ~ 1/(alphasMax - alphas)^5 -> crash).
// max(pff, pffDryMin) gives every DENSE dry cell (alphas > alphasMinFriction,
// so the dilute plume is excluded) a floor of the order of the weight of one
// cell (rhoS.g.hCell ~ 600 Pa here), i.e. a regain of the angle of repose
// (the 1:8 runup beach is ~ 7 deg, stable sand ~ 30 deg, the closure cannot
// see that).  The floor is gated by (1 - airborne): when airborneSediment is
// off, airborne = 1 everywhere (see below), the term is exactly zero and the
// reference/CI runs are bit-for-bit unchanged; in the water column airborne
// = 1 too, so only the emerged dry part is floored, the submerged bed keeps
// its plain Johnson-Jackson pressure (the on/off rvo metrics are untouched).
// Off by default (0 Pa) like the rest of the closure.
dimensionedScalar pffDryMin
(
    dimensionedScalar::getOrDefault
    (
        "pffDryMin",
        twophaseRASProperties,
        dimensionSet(1, -1, -2, 0, 0, 0, 0),
        0.0
    )
);

// Conservative transport of the water, alphaf*gamma (gammaEqnConservative.H).
// Off by default: gammaEqn.H is used.
Switch gammaConservative
(
    twophaseRASProperties.getOrDefault<Switch>("gammaConservative", false)
);
if (gammaConservative)
{
    // gammaEqnConservative.H needs the flux of alphaEqn.H
    mesh.setFluxRequired(alphas.name());
}

// Sand transported by its own flux, phis*alphas (alphaEqn.H), off by default
Switch directSolidFlux
(
    twophaseRASProperties.getOrDefault<Switch>("directSolidFlux", false)
);

// Flux of sand of the last solution of alphaEqn.H (gammaConservative)
surfaceScalarField phiAlphas
(
    IOobject
    (
        "phiAlphas",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    fvc::interpolate(alphas)*phis
);
alphaf.oldTime();

// Convection of Us weighted by the sand fraction (pU/UEqns.H), off by default
Switch alphaConvection
(
    twophaseRASProperties.getOrDefault<Switch>("alphaConvection", false)
);

// Drag of the cells without sediment (liftDragCoeffs.H): where alphas is below
// alphasEmpty, Us relaxes to Uf within tauEmpty.  Off by default (0).
dimensionedScalar alphasEmpty
(
    dimensionedScalar::getOrDefault
    (
        "alphasEmpty",
        twophaseRASProperties,
        dimless,
        0.0
    )
);

dimensionedScalar tauEmpty
(
    dimensionedScalar::getOrDefault
    (
        "tauEmpty",
        twophaseRASProperties,
        dimTime,
        1.0e-4
    )
);

// Layer E (L3): static-friction branch of the emerged dry bed.
//
// The J-J closure is purely local (pff is the overburden of the column,
// transmitted by -grad(pff)/(alphas+alphasSmall)) with no static-friction
// branch: an emerged dry slope at rest has no shear strength, creeps down-
// slope, piles up at its toe and compacts the deep column past alphasMax
// (pff ~ 1/(alphasMax-alphas)^5 -> crash, measured on pistonBeachRunup at
// t ~ 0.19 s coarse / 0.43 s fine, before the wave even arrives).  This
// layer treats the packed DRY bed as the rigid granular body it physically
// is: on the locked cells Us is frozen to zero and alphas is not advected
// (no phir interface-washing either), i.e. a granular pile below its angle
// of repose neither creeps nor reorganises.  The mask
//     bedLockMask = pos(alphas - alphasMinFriction)    (dense, not the plume)
//                 * (1 - airborne)                     (dry, not in water)
//                 * pos(bedLockUsMag - mag(Us))        (at rest)
// releases the moment the surf arrives (gamma rises -> airborne -> 1) and
// never locks the dilute airborne plume (alphas < alphasMinFriction) nor the
// submerged bed (airborne = 1).  Gated twice: by the "bedLock" switch (off
// by default -> mask stays 0 -> bit-identical) and by (1 - airborne), which
// is exactly zero when airborneSediment is off (airborne = 1 everywhere),
// so the reference/CI runs are bit-for-bit unchanged.
Switch bedLock
(
    twophaseRASProperties.getOrDefault<Switch>("bedLock", false)
);

// Threshold on |Us| below which a dense dry cell counts as "at rest".  Cells
// already in motion (0.1 mm/s and above) are never frozen: only the still
// bed is locked, nothing that is genuinely being eroded or transported.
dimensionedScalar bedLockUsMag
(
    dimensionedScalar::getOrDefault
    (
        "bedLockUsMag",
        twophaseRASProperties,
        dimVelocity,
        1.0e-4
    )
);

volScalarField bedLockMask
(
    IOobject
    (
        "bedLockMask",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

// Layer F (L4): depth-resolved hydrostatic support floor for the packed bed
// ("bedSupport" switch, off by default).  The Johnson-Jackson overburden is
// recovered from alphas through pff(a) ~ (a - aMin)^3/(aMax - a)^5, a map
// that is singular at alphasMax: on the beach the hydrostatic init
// (0_org/alpha.solid, same aRef/split below) lands only ~93 % of the column
// support and the residual deficit drains the deep bed into compaction
// (alphas -> alphasMax, the closure pff saturates its 1e-3 denominator at
// ~ 1.4e10 Pa, Us explodes and the run dies at t ~ 0.18 s -- measured on
// pistonBeachRunup for EVERY dry-beach remedy: v7 clamp, v8 clamp, bedLock;
// the crash cell is the submerged deep shore cell (x ~ 9.9, gamm == 1) which
// no dry-only remedy covers, see docs/solidphase_in_air.md).  This floor
// re-arms, on every closure call, exactly the hydrostatic target the init
// was aiming at,
//     P(z) = aRef (rhoS - rhoW) g hWet + aRef rhoS g hDry
// with the same wet/dry split at the still water level as 0_org/alpha.solid
// (the constants below MUST mirror that file), so every packed cell holds at
// least its static column support: the bed is genuinely at rest until the
// surf arrives, transient overloads push pff above the floor and the J-J
// dynamics respond normally, and alphas stays away from alphasMax -- no
// fragile a->pff inversion.  Gated by the bedSupport switch and, at use, by
// pos(alphas - alphasMinFriction): off by default the floor is identically
// zero and pff is untouched bit-for-bit (reference/CI runs unchanged).
Switch bedSupport
(
    twophaseRASProperties.getOrDefault<Switch>("bedSupport", false)
);

volScalarField bedSupportFloor
(
    IOobject
    (
        "bedSupportFloor",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimPressure, 0.0)
);

if (bedSupport)
{
    // Beach geometry and constants, mirrored from 0_org/alpha.solid (the case
    // they were written for): flume floor rigid up to the beach toe at
    // (x = 3 m, y = 0.16 m), then a continuous 1:8 slope to y = 1.035 m at
    // the outlet wall; still water level y = 0.75 m.  Static, computed once.
    const scalar toeX = 3.0, toeY = 0.16, slopeInv = 8.0, swl = 0.75;
    const scalar aRefF = 0.60, rhoSF = 2650.0, rhoWF = 1000.0;
    const scalar gF = mag(gravity).value();
    const vectorField& Cc = mesh.C();
    forAll(Cc, i)
    {
        const scalar xx = Cc[i].x();
        const scalar yy = Cc[i].y();
        scalar yBed = toeY;
        if (xx > toeX)
        {
            yBed = toeY + (xx - toeX)/slopeInv;
        }
        const scalar depth = yBed - yy;   // air above the bed / concrete floor
        if (depth <= 0)
        {
            continue;
        }
        const scalar hWet = max(0.0, min(yBed, swl) - yy);
        const scalar hDry = max(0.0, yBed - max(yy, swl));
        bedSupportFloor[i] =
            aRefF*(rhoSF - rhoWF)*gF*hWet + aRefF*rhoSF*gF*hDry;
    }
    Info<< "Hydrostatic bed support floor (L4, bedSupport true): "
        << "max " << max(bedSupportFloor).value() << " Pa" << endl;
}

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
