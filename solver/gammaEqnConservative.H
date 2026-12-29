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
// Transport of the water, conservative form (gammaConservative on).
//
// gamma is the water fraction of the fluid, alphaf*gamma the water fraction of
// the cell.  gammaEqn.H solves ddt(gamma) + div(phif*gamma) - gamma*div(phif) = 0,
// which conserves the volume of water only where alphaf is uniform: at the
// surface of the bed, alphaf jumps from 1 to 0.4 and the water leaving a cell is
// not the water entering the next one.  Here the unknown is weighted by alphaf,
//     ddt(alphaf*gamma) + div((phi - phiAlphas)*gamma) = 0,
// with the flux of fluid phi - phiAlphas of alphaEqn.H, so that a uniform gamma
// stays uniform.
{
    const word gammaScheme("div(phi,gamma)");
    const word gammarScheme("div(phir,gamma)");

    #include "updateSurfaceTension.H"

    const surfaceScalarField phiFa("phiFa", phi - phiAlphas);
    const surfaceScalarField alphaff(fvc::interpolate(alphaf));

    surfaceScalarField phic(cAlpha*mag(phi/mesh.magSf()));
    if (icAlpha > 0)
    {
        phic *= (1.0 - icAlpha);
        phic += (cAlpha*icAlpha)*fvc::interpolate(mag(U));
    }
    surfaceScalarField::Boundary& phicBf = phic.boundaryFieldRef();
    forAll(phicBf, patchi)
    {
        if (not phicBf[patchi].coupled())
        {
            phicBf[patchi] == 0;
        }
    }

    // Zero but for the clipping of alphas: keeps gamma bounded
    const volScalarField contErrFluid
    (
        "contErrFluid",
        fvc::ddt(alphaf) + fvc::div(phiFa)
    );

    fvScalarMatrix gammaEqn
    (
        fv::EulerDdtScheme<scalar>(mesh).fvmDdt(alphaf, gamma)
      + fv::gaussConvectionScheme<scalar>
        (
            mesh,
            phiFa,
            upwind<scalar>(mesh, phiFa)
        ).fvmDiv(phiFa, gamma)
      - fvm::Sp(contErrFluid, gamma)
    );
    gammaEqn.solve();

    surfaceScalarField gammaPhiA("gammaPhiA", gammaEqn.flux());

    for (int aCorr = 0; aCorr < nGammaCorr; aCorr++)
    {
        #include "updateSurfaceTension.H"

        const surfaceScalarField phirc(alphaff*phic*nHatf);

        const surfaceScalarField gammaPhiUn
        (
            fvc::flux(phiFa, gamma, gammaScheme)
          + fvc::flux
            (
                -fvc::flux(-phirc, (1.0 - gamma), gammarScheme),
                gamma,
                gammarScheme
            )
        );
        surfaceScalarField gammaPhiCorr(gammaPhiUn - gammaPhiA);
        const volScalarField gamma0("gamma0", gamma);

        MULES::correct
        (
            alphaf, gamma, gammaPhiUn, gammaPhiCorr, oneField(), zeroField()
        );

        // Under-relax the correction for all but the 1st corrector
        if (aCorr == 0)
        {
            gammaPhiA += gammaPhiCorr;
        }
        else
        {
            gamma = 0.5*gamma + 0.5*gamma0;
            gammaPhiA += 0.5*gammaPhiCorr;
        }
    }

    // Flux of water per unit of fluid, for the momentum equation of the fluid.
    // The flux of fluid is the one of gammaEqn.H, phi - alphas*(phis - phif): it
    // is phif on a static mesh, and follows phi after a motion of the mesh.
    // Without sediment, gammaPhi is the flux of the transport of gamma above.
    const surfaceScalarField phifc(phi - (scalar(1) - alphaff)*(phis - phif));
    const surfaceScalarField gammaUp
    (
        upwind<scalar>(mesh, phiFa).interpolate(gamma)
    );
    gammaPhi =
        gammaUp*phifc + (gammaPhiA - gammaUp*phiFa)/max(alphaff, alphafSmall);

    rhoPhi = gammaPhi*(rhow - rhog) + phif*rhog;
}
