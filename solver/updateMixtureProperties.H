/*---------------------------------------------------------------------------*\
Copyright (C) 2024 Antoine Mathieu, Cyrille Bonamy, Julien Chauchat,
                   Tian-Jian Hsu and contributors

License
    This file is part of SedInterFOAM.

    SedInterFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    SedInterFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with SedInterFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/
// Update the properties of the fluid phase (water + gas mixture) and of the
// mixture from the dispersed phase fraction alphas and the water fraction
// gamma. This is the single place in the time loop where alphaw, alphag,
// alphafStab, muf, nuf, rhof and rho are computed, so that all the models use
// a consistent set of properties.

alphaw = gamma*alphaf;
alphag = min(max(1.0 - alphaw - alphas, scalar(0)), scalar(1.0));
alphafStab = max(alphaf, alphafSmall);

muf = (alphaw*rhow*nuw + alphag*rhog*nug)/alphafStab;
nuf = (alphaw*nuw + alphag*nug)/alphafStab;
rhof = (alphaw*rhow + alphag*rhog)/alphafStab;
rho = alphaw*rhow + alphag*rhog + alphas*rhos;

// Air-borne sediment layers A and B (see createClosureFields.H). Off by
// default: airborne stays 1 everywhere and the effective properties are the
// mixture fields, so the reference behaviour and the CI runs are bit-for-bit
// unchanged. When on, gamma evolves each time step so the airborne detection
// and the carrier-phase effective properties must be refreshed here, after
// the water fraction has been updated.
if (airborneSediment)
{
    // Smooth ramp on gamma (smoothstep polynomial, no hard jump): airborne =
    // 1 in the water column (gamma >= gammaAirUpper) -> 0 in pure air
    // (gamma <= gammaAir). Multiplying the singular contact pressure by
    // airborne (callGranularStress.H) therefore masks it in the air and
    // re-arms it smoothly across the free surface.
    volScalarField airborneRatio((gamma - gammaAir)/gammaBand);
    airborneRatio = min(max(airborneRatio, scalar(0)), scalar(1));
    airborne =
        airborneRatio*airborneRatio*(3.0 - 2.0*airborneRatio);

    // Effective carrier-phase properties seen by the drag laws
    // (layer B): pure gas once the cell is airborne, mixture values in
    // the water column, smooth blend in the transition band.
    rhofEff = airborne*rhof + (1.0 - airborne)*rhog;
    nufEff = airborne*nuf + (1.0 - airborne)*nug;
}
else
{
    rhofEff = rhof;
    nufEff = nuf;
}
