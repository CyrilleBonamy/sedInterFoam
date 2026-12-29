/*---------------------------------------------------------------------------*\
Copyright (C) 2024 Antoine Mathieu, Cyrille Bonamy, Julien Chauchat,
                   Tian-Jian Hsu and contributors

License
    This file is part of SedInterFOAM.

    SedInterFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    SedFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with SedInterFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/
{
    word scheme("div(phi,alphas)");
    word schemer("div(phir,alphas)");

    //#include "updateSurfaceTension.H"

    // Layer E (L3): static-friction branch of the emerged dry bed (see
    // createClosureFields.H).  Re-evaluate the lock mask at each alpha solve:
    // on the packed DRY cells below the motion threshold the bed is the rigid
    // granular body it is, so alphas is not advected on them (no down-slope
    // creep of the dry slope, no phir interface-washing at the shoreline).
    // Gated by the "bedLock" switch: off by default, the mask stays 0 and
    // the equation below is untouched (reference/CI runs bit-for-bit
    // unchanged); (1 - airborne) is exactly zero when airborneSediment is off
    // (airborne = 1 everywhere), so the mask cannot arm in that configuration.
    if (bedLock)
    {
        bedLockMask =
            pos(alphas - alphasMinFriction)
          * (1.0 - airborne)
          * pos(bedLockUsMag - mag(Us));
        bedLockMask.correctBoundaryConditions();
    }

    surfaceScalarField phir("phir", phis - phif);

    for (int acorr=0; acorr<nAlphasCorr; acorr++)
    {

        alphas.correctBoundaryConditions();
        // phi*alphas + phir*(1 - alphas)*alphas is phis*alphas only if alphas is
        // interpolated in the same way in the two terms.  At the surface of the
        // bed it is not, and the seepage of the water moves sand at rest.
        fvScalarMatrix alphasEqn
        (
            directSolidFlux
          ? (fvm::ddt(alphas) + fvm::div(phis, alphas, scheme))
          : (
                fvm::ddt(alphas)
              + fvm::div(phi, alphas, scheme)
              + fvm::div
                (
                    -fvc::flux(-phir, (1.0-alphas), schemer), alphas, schemer
                )
            )
        );

        alphasEqn.relax();
        alphasEqn.solve();
        if (gammaConservative)
        {
            phiAlphas = alphasEqn.flux();
        }

        if (bedLock)
        {
            // Layer E (L3): freeze alphas to its start-of-step value on the
            // locked cells: d(alphas)/dt = 0 there, the pile keeps its shape
            // (neither the down-slope creep nor the phir interface-washing
            // at the shoreline acts on it) until the surf arrives and the
            // mask releases (see createClosureFields.H).  With bedLock off
            // the mask is 0 and this is the exact identity: reference/CI
            // runs are untouched.
            alphas =
                (1.0 - bedLockMask)*alphas
              + bedLockMask*alphas.oldTime();
        }

        if (packingLimiter)
        {
            int i=0;
            while (i<100 && max(alphas).value()>=alphasMax.value())
            {
                #include "packingLimiter.H"
                i++;
            }
        }
        alphas.min(alphasMax);
        alphas.max(0);
        alphaf = min(max(1.0-alphas, scalar(0)), scalar(1.0));
        #include "updateMixtureProperties.H"
        voidFrac = 1.0 - gamma;

        //alphaw += alphag*pos(alphas-alphag)*pos(alphaw-0.1)*pos(0.99-alphaw);
        //alphag *= (1-pos(alphas-alphag)*pos(alphaw-0.1)*pos(0.99-alphaw));

        if (debugInfo)
        {
            Info<< "Dispersed phase volume fraction = "
            << alphas.weightedAverage(mesh.V()).value()
            << "  Min(alphas) = " << gMin(alphas)
            << "  Max(alphas) = " << gMax(alphas)
            << endl;
            Info<< "Carrier phase volume fraction = "
            << alphaw.weightedAverage(mesh.Vsc()).value()
            << "  Min(" << alphaw.name() << ") = " << min(alphaw).value()
            << "  Max(" << alphaw.name() << ") = " << max(alphaw).value()
            << endl;
        }
        // Construct the comp   lete mass flux
        /*rhoPhi =
            gammaPhi*(rhow-rhog)
            + phif*rhog
            + fvc::flux(-phir, gamma*alphas, gammarScheme)*(rhow-rhog);*/
    }
}
