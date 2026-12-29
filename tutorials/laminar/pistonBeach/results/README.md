# Run results of the pistonBeach tutorial

> **2026-12-29: `piston20f/` is outdated.** It was computed before the
> absolute-flux fix (water created at the paddle, wave of 11.3 cm). The figures
> and values of the manual now come from the run with the fix and
> `maxDeltaT 0.0025`:
> `oar_revalidate/tuto_piston/foam_absflux/pistonBeach_dt0.0025`, measured with
> `oar_revalidate/measure_piston.py`. The run with the piston at rest is
> `pistonBeach_still`, next to it.

`piston20f/` holds the complete output of the 20 s run used for the figures
of the manual (`doc/images/pistonBeach*.png`) and for every measured value of
the "Validation" section of `doc/tutorials_DyM.doc`.

These files are **not versioned** (2 GB, see `.gitignore` in this folder):
they are a local archive, kept here so that a purge of `/tmp` does not lose
them.

## What the run is

The tutorial case, unchanged, except for the write interval:

| Setting | Tutorial (`system/controlDict`) | This run |
|---|---|---|
| `endTime` | 20 s | 20 s |
| `writeInterval` | 0.5 s | **0.1 s** |

The finer output is needed by the free-surface time series: 0.5 s gives only
three samples per wave period, which folds the harmonics of the 1.5 s wave
onto the fundamental.

## How it was produced

```bash
cp -r tutorials/laminar/pistonBeach piston20f && cd piston20f
rm -rf 0 processor* constant/polyMesh dynamicCode postProcessing
cp -r 0_org 0
sed -i 's/^writeInterval .*/writeInterval   0.1;/' system/controlDict
blockMesh
decomposePar -constant                   # motionDiffusivity is a field
mpirun -np 4 sedInterFoam -parallel      # 649 s on 4 cores
reconstructPar -constant -time '0.1:20'  # 41 s
```

The solver writes only in `processor*/`; the `processor*` folders were left
out of this copy, the time directories below are the reconstructed fields.

## Content

- `0/` — initial fields regenerated from `0_org`; `alpha.solid` there is a
  `#codeStream` field, which `fluidfoam` cannot read, so use `0.1/` for the
  initial state;
- `0.1/` … `20/` — 200 output times with their own `polyMesh` (moving mesh),
  9.5 MB each;
- `constant/`, `system/` — the case as it ran;
- `log.sedInterFoam`, `log.blockMesh`, `log.decomposePar`,
  `log.reconstructPar`.

## Using it

```bash
cd tutorials/laminar/pistonBeach
python3 ../../Py/plot_pistonBeach.py results/piston20f /tmp/figs
```

regenerates the five figures of the manual. A quick check of the values
quoted in the documentation:

```bash
python3 - <<'EOF'
import sys; sys.argv = ['x']
sys.path.insert(0, 'tutorials/Py')
import numpy as np, plot_pistonBeach as m
c = 'tutorials/laminar/pistonBeach/results/piston20f'
x, bed = m.bed_profile(c, 'latestTime')
d = bed - m.initial_bed(x)
print('erosion %+.1f cm at %.2f m, deposition %+.1f cm at %.2f m'
      % (100*np.nanmin(d), x[np.nanargmin(d)],
         100*np.nanmax(d), x[np.nanargmax(d)]))
EOF
```
