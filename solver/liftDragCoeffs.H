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
volScalarField magUr
(
    mag(-Us + Uf)
);

volScalarField Ks(drags->K(magUr));

K = Ks;

if (dragPhase == "fluid")
{
    volScalarField Kf(dragf->K(magUr));
    K = Kf;
}
else if (dragPhase == "blended")
{
    volScalarField Kf(dragf->K(magUr));
    K = (alphaf*Ks + alphas*Kf);
}

// Cells without sediment: the solid velocity has no physical meaning there, but
// its equation (per unit of alphas) still makes it fall, up to the terminal
// velocity of a grain in the air (11 m/s for 3 mm).  The convection term then
// brings this velocity into the surface cells of the bed.  Tie it to the
// velocity of the fluid with an implicit drag (alphasEmpty 0: off).
if (alphasEmpty.value() > 0)
{
    K += pos(alphasEmpty - alphas)*rhos/tauEmpty;
}

volVectorField liftCoeff
(
    Cl*(alphaf*rhof + alphas*rhos)*((-Us + Uf) ^ fvc::curl(U))
);
