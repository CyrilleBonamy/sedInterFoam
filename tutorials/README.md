# Tutorials

Every case is scriptable with `./Allrun` (mesh, initialisation, solver) and can
be cleaned with `./Allclean`. `Allrun` stops at the first failing step, so a
solver crash is reported by a non-zero exit code — this is what the CI uses.

## Cases

| Case | Physics | External tools | In CI | Short run |
|------|---------|----------------|-------|-----------|
| `laminar/damBreak` | 2D dam break over a sediment bed | — | **yes** | `system/controlDict_CI` |
| `laminar/sloshingTank` | 2D sloshing tank, moving-mesh (ALE) | — | **yes** | `system/controlDict_CI` |
| `laminar/mixerAMI2D` | 2D mixing tank, rotating mesh + sliding AMI (topology change) | — | **yes** | `system/controlDict_CI` |
| `laminar/pistonBeach` | 2D piston wave maker over an erodible, submerged beach (morphing mesh) | — | **yes** | `system/controlDict_CI` |
| `laminar/pistonPorousBeach` | 2D piston wave maker and porous beach (`fvOptions` source on `U.fluid`), no sediment | — | **yes** | `system/controlDict_CI` |
| `laminar/pistonBeachBreaking` | breaker (`H/h > 1` at the beach crest, crest at 0.68 m) over a submerged sand beach — test bench of the **airborne-sediment closure** (off by default, `on` here) | — | no | `system/controlDict_CI` |
| `laminar/pistonBeachRunup` | breaker and run-up on an emerged sand beach (airborne-sediment and dry-bed closures `on`) | — | no | `system/controlDict_CI` |
| `laminar/1DBedLoad` | 1D bed load, laminar | — | **yes** | `system/controlDict_CI` |
| `laminar/1DSedim` | 1D sedimentation column | — | **yes** | `system/controlDict_CI` |
| `RAS/1DSheetFlow` | 1D sheet flow, RANS | — | **yes** | `system/controlDict_CI` |
| `RAS/Sumer2011` | 2D sheet flow, RANS, waves | swak4Foam, waves2Foam | no | — |
| `LES/Sumer2011` | 3D sheet flow, LES, waves | swak4Foam, waves2Foam | no | — |
| `RAS/Dohmen-Janssen2002` | 2D oscillatory sheet flow, RANS | swak4Foam, waves2Foam | no | — |

The eight CI cases use small meshes (100–24 000 cells) and a shortened
`controlDict_CI` (end time of 0.05 to 1 s). The three wave cases need
`funkySetFields` (swak4Foam) and `setWaveField` (waves2Foam), use meshes of
about 1e6 cells built with `snappyHexMesh`, and run for tens of seconds of
physical time: they are therefore kept out of the CI matrix and must be run
manually.

`laminar/pistonBeach` is the only case that combines a **moving wall** with a
free surface and an erodible bed.  The piston is the whole inlet wall
(`y = 0.16` to `1.2 m`): its displacement (amplitude `a = H/(2 m1)`, `m1`
being the piston transfer function) is imposed with
`oscillatingDisplacement` and the mesh morphs with `displacementLaplacian`.

`laminar/pistonBeachBreaking` is the **test bench** of the
airborne-sediment closure (`docs/solidphase_in_air.md`), built on the
`pistonBeach` wave maker but with a **10 m flume** whose beach sits right in
front of the paddle: the piston stroke is doubled (`H = 0.20 m` nominal) and
the 1:8 sand beach rises from the toe at `x = 3 m` to a crest at `y = 0.68 m`
under the 0.75 m still water level, so the fresh cnoidal front (`H ~ 0.2-0.3 m`)
shoals over only 0.07 m of water at the crest (`H/h > 1`, measured `H ~ 0.10 m`),
breaks/overtops there.  No sand reaches the air since the correction of the
sand momentum at the water/air interface (Lot I of `docs/CHANGELOG.md`).  In a long flume the same
wave would lose most of its height over the approach and arrive too small to
break (`H/h ~ 0.35` < 0.5), so the beach is placed in the first metres, where
the wave is still fresh.  The case switches on `airborneSediment` in
`constant/twophaseRASProperties` (layers A + B + C, off by default in the rest
of the repository) and is kept **out of the CI** on purpose (off/on pair, §2.2
of the doc).

The flume is 20 m long and 1.2 m high:

- water from `y = 0.16 m` (flume floor) to `y = 0.75 m`, i.e. 0.59 m deep;
- a **rigid** floor from the paddle to `x = 15 m`, as in a laboratory flume;
- an erodible bed over the last 5 m only: a 1:8 beach from its toe at
  `x = 15 m` (`y = 0.16 m`) up to `y = 0.46 m` at `x = 17.4 m`, then a flat
  crest (0.29 m of water) up to the outlet wall.

Five choices keep the case within what SedFoam can model:

- The piston stroke is absorbed by a 1.5 m **buffer** next to the paddle, so
  that the mesh is completely static from `x = 1.5 m` on: the diffusivity is
  read from `constant/motionDiffusivity` (`1e-4` for `x < 1.5 m`, `1`
  downstream), and the cells of the buffer are compressed by at most 4 % at
  the end of the stroke (the displacement has fallen to 0.07 mm at
  `x = 1.5 m` and is exactly zero on the beach).

  A sediment bed cannot be carried by a moving mesh: with
  `inverseDistance (piston)` -- for which the displacement decays only as
  `1 - x^2/L^2`, i.e. 1.8 cm of the 4.18 cm stroke at the beach toe -- the
  beach cells move, the bed surface loses about 0.01 of volume fraction per
  *time step* while the cell just above gains as much, so the surface creeps
  up one cell every 0.5 s whatever the time step and `pff` diverges within
  0.1 s.

  `displacementLaplacian` accepts several diffusivities (`uniform`,
  `inverseDistance` and its face/point variants, `inverseVolume`,
  `directional`, `file`, ...); why this case needs a `file` (a set profile
  that reaches exactly zero before the sand) rather than the usual
  `inverseDistance` is documented in `laminar/pistonBeach/README.md`.
- `alpha.solid` is transported with `Gauss limitedLinear01 1`.  With
  `Gauss vanLeer` the scheme undershoots below zero, the solver clips the
  undershoot (`alphas.max(0)`) and thereby *creates* sediment at 0.5 %/s of
  the bed mass, accelerating; `limitedLinear01` keeps the volume fraction in
  `[0, 1]` and conserves `sum(alpha.solid*V)` to 1e-6 over the whole run.
- The bed must not touch the paddle, which is why the first 15 m of floor are
  rigid.  The sand is carried by the flow, not by the mesh, so a moving wall
  in contact with the bed would push sand into the fixed cells in front of it,
  and `alpha.solid` would reach `alphasMax` at once.
- The bed is initialised at its **dense hydrostatic equilibrium**
  (`alpha.solid` from 0.605 just under the surface to 0.618 at the bottom,
  obtained by inverting the Johnson-Jackson contact pressure `pff`),
  not as a loose `alpha.solid = 0.5` layer.  A loose bed compacts at the
  settling velocity of the sand and drives `pff` to its singular value at
  `alphasMax`.
- The beach is **submerged** and the wave does not break on it: it arrives
  at the crest with a peak-to-peak range of 14 cm in 0.29 m of water, i.e.
  `H/h = 0.49`, at the breaking limit of about 0.5.  A breaking wave throws a sand plume into
  the air, and SedFoam does not model the air/sediment interaction: sand in
  air falls at the air terminal velocity, compacts and makes the same `pff`
  blow-up.  An emerged (dry) beach needs the closures of
  `laminar/pistonBeachRunup`.
- **`nuMax 1e2`** in `constant/transportProperties`: the Coulomb friction is a
  viscosity bounded by `nuMax`.  With 1 m2/s the 1:8 slope flows and the bed
  changes by 6 cm in 20 s, even with the piston at rest.

The flat parts of the bed (the toe and the crest) are placed on mesh **faces**
(multiples of `dy = 2 cm`), never on a cell centre: a surface falling on a
cell centre leaves the first bed cell empty or filled depending on round-off.
The 1:8 slope cannot follow the faces, so it is cut as a staircase of full
cells; the first wave resets it to a continuous surface without moving the
bed mass.

The mesh is coarse on purpose (21 600 cells, `dx = 5 cm`, `dy = 2 cm`): the
full 20 s run (13 wave periods, 8000 time steps at `dt = 2.5 ms`; the wave
train needs 9 s to reach `x = 12 m` and is settled on the beach after about
12 s) takes about 1 hour in serial, while still resolving the
wave, its shoaling on the beach and the bed evolution.

The wave is characterised on its last period (18.5 to 20 s), when it is
settled over the whole flume.  The tutorial writes every 0.5 s, i.e. three
samples per period: the harmonics of the wave then fold onto the fundamental,
so the statistics below come from the same case rerun with `writeInterval
0.1`; the wave height at a station is the peak-to-peak
range of the free surface over the period, and the incident and reflected
waves are separated by a least-squares fit of `I exp(ikx) + R exp(-ikx)` on
the rigid floor:

- wavelength `L = 2.98 m` against `2.98 m` for the linear dispersion relation
  of `T = 1.5 s` in `h = 0.59 m`, and a wave train that travels at 1.4 m/s, the
  group velocity;
- incident wave height `H = 8.5 cm` for a 4.18 cm stroke, against 10 cm in the
  linear wave-maker theory, and a reflected wave of 0.6 cm (reflection
  coefficient 0.07).  The difference comes from the first-order time scheme:
  `H = 7.3 cm` with `dt = 5 ms`, and 9.7 cm extrapolated to `dt = 0`;
- local range 9.9 cm at `x = 5 m`, 10.0 cm at `x = 12 m`, and 14.3 cm over the
  beach crest, where the depth has halved and the wave shoals.

After 20 s the bed has changed by less than one cell (-1.6/+0.2 cm, for
`dy = 2 cm`): the beach holds.  With the piston at rest the change is
-1.4/+0.6 cm.  The beds with and without the wave differ by one cell at most
(1.7 cm; 0.58 cm RMS), so **the effect of the wave on the bed is below the
resolution of the mesh**.  The volume of water is constant to 1e-5 and the sand
mass to `1e-6` (`sum(alpha.solid*V) = 0.596448`), and the contact pressure stays
at its hydrostatic value (`max(pff) = 4.6 kPa`).

## Running a case

Standard run (full physical time, as configured in `system/controlDict`):

```bash
cd tutorials/laminar/damBreak
./Allclean && ./Allrun
```

Short run, as done by the CI (only for the cases with a `controlDict_CI`):

```bash
cd tutorials/laminar/damBreak
cp -f system/controlDict_CI system/controlDict
./Allclean && ./Allrun
```

The three wave cases and `pistonBeach` are meant to be run in parallel
(`decomposePar`, `runParallel`, `reconstructPar` are already scripted); pass
`-parallel`:

```bash
cd tutorials/RAS/Sumer2011
./Allclean && ./Allrun -parallel
```

The number of subdomains is set in `system/decomposeParDict`.  For
`pistonBeach` (21 600 cells, a 2D slice) four subdomains along the flume turn
the 1 h serial run into about 20 min: on a 2 s sample the solver time drops
from 179 s to 56 s, a speed-up of 3.2.  The scaling is only modest because the
case is small and 2D, and because one rank necessarily carries the whole
paddle buffer where the mesh moves.

Since v2506 `decomposePar` no longer copies `constant/` into the
`processor*` directories.  That is harmless when `constant/` only holds
dictionaries, but `pistonBeach` keeps a *field* there
(`constant/motionDiffusivity`, a `#codeStream` `surfaceScalarField` read by
the motion solver), so it must be decomposed with `-constant`:

```bash
decomposePar -constant       # otherwise: cannot find file
                             # ".../processor0/constant/motionDiffusivity"
```

`-constant` also means the `#codeStream` code is compiled once, on the whole
mesh, and the ranks read a properly decomposed field instead of each
recompiling it.

Of the CI cases, only `pistonBeach` and `pistonPorousBeach` have a
`system/decomposeParDict`; the CI runs them in serial.

The solver output is written by `runApplication` to `log.sedInterFoam`
(`log.blockMesh`, `log.setFields`, ... for the other steps).

## Checking a run

The CI applies the following checks to `log.sedInterFoam`; they can be reused
locally:

```bash
endTime=$(foamDictionary system/controlDict -entry endTime -value)
test -d "$endTime"                                     # end time written
grep -q '^End$' log.sedInterFoam                        # normal termination
! grep -qE 'FOAM FATAL|Segmentation fault|sigFpe' log.sedInterFoam
! grep -qiE '\b(nan|inf)\b' log.sedInterFoam            # no NaN/Inf
```

## Requirements

- OpenFOAM ESI (tested with v2606, CI builds with the latest `openfoam-dev`
  image).
- waves2Foam: **optional** at build time. When its `bin/bashrc` is sourced the
  solver is compiled with `-DWITH_WAVES2FOAM` and the wave generation /
  relaxation zone features are available; otherwise it builds and runs without
  them. The CI cases do not use the waves2Foam wave generation: their
  `constant/waveProperties` declares no relaxation zone (the file must still be
  present because the waves-enabled solver reads it unconditionally). The
  three wave cases (`RAS/Sumer2011`, `LES/Sumer2011`,
  `RAS/Dohmen-Janssen2002`) require waves2Foam.
- GSL: only when building with waves2Foam.
- swak4Foam: only for the three cases using `funkySetFields`.
