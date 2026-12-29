<p align="center"><img src="doc/images/sedinterfoam_logo.png" alt="sedInterFoam" width="420"></p>

[![Release](https://img.shields.io/badge/release-2606-blue.svg)](http://github.com/SedFoam/sedInterFoam)
[![OpenFOAM v2606](https://img.shields.io/badge/OpenFOAM-v2606-brightgreen.svg)](https://openfoam.com/)

sedInterFoam is a three-dimensional two-phase flow solver with the resolution
of a free surface, developed for sediment transport applications. It is
extended from [sedFoam](https://github.com/SedFoam/sedFoam), itself extended
from `twoPhaseEulerFoam` available in the 2.1.0 release of the open-source CFD
toolbox OpenFOAM.

The solver is in development; pull requests are encouraged.

## Prerequisites

- OpenFOAM (ESI) **v2606** (tested locally; the CI builds with the latest
  `opencfd/openfoam-dev` image).
- **waves2Foam** built and its `bin/bashrc` sourced. waves2Foam is **optional**
  at compile time: if its environment is not sourced, the solver builds and
  runs without the wave generation / relaxation zone features (see
  `solver/Make/options`). The wave tutorials (`RAS/Sumer2011`,
  `LES/Sumer2011`, `RAS/Dohmen-Janssen2002`) require it.
- **GSL** (GNU Scientific Library), also needed by waves2Foam.
- swak4Foam, only for the wave tutorials (`funkySetFields`).

## Installation

```bash
export WM_PROJECT_USER_DIR=$HOME/OpenFOAM   # or your user project dir

# 1. Build waves2Foam if needed (optional, only for the wave cases)
git clone https://github.com/sedfoam/waves2foam /tmp/waves2foam
cd /tmp/waves2foam && ./Allwmake && cd -

# 2. Build sedInterFoam
source /tmp/waves2foam/bin/bashrc           # optional, see below
cd $WM_PROJECT_USER_DIR
git clone --recurse-submodules https://github.com/CyrilleBonamy/sedInterFoam.git sedInterFoam
cd sedInterFoam
./Allwclean
./Allwmake
```

Without a sourced waves2Foam environment the solver builds and runs with the
wave features compiled out (see `solver/Make/options`). The Continuous
Integration recipe (`.github/workflows/build.yml`) documents a known-good
build order. See `docs/CHANGELOG.md` for the revision history.

## Tutorials

| Case | Physics | External tools | In CI |
|------|---------|----------------|-------|
| `laminar/damBreak` | 2D air–water dam break (no sediment) | — | **yes** |
| `laminar/1DBedLoad` | 1D bed load, laminar | — | **yes** |
| `laminar/1DSedim` | 1D sedimentation column | — | **yes** |
| `RAS/1DSheetFlow` | 1D sheet flow, RANS | — | **yes** |
| `laminar/sloshingTank` | 2D sloshing tank, rigid mesh motion | — | **yes** |
| `laminar/mixerAMI2D` | 2D stirred tank, rotating AMI | — | **yes** |
| `laminar/pistonBeach` | piston wave maker over an erodible beach | — | **yes** |
| `laminar/pistonPorousBeach` | piston wave maker and porous beach (`fvOptions`), no sediment | — | **yes** |
| `laminar/pistonBeachBreaking` | wave breaking over a submerged sand beach (airborne sediment) | — | no |
| `laminar/pistonBeachRunup` | wave breaking and run-up on an emerged sand beach | — | no |
| `RAS/Sumer2011` | 2D sheet flow, RANS, waves | swak4Foam, waves2Foam | no |
| `LES/Sumer2011` | 3D sheet flow, LES, waves | swak4Foam, waves2Foam | no |
| `RAS/Dohmen-Janssen2002` | 2D oscillatory sheet flow, RANS | swak4Foam, waves2Foam | no |

See `tutorials/README.md` for how to run and check a case.

## Documentation

The user manual is in `doc/`: it describes the governing equations, the
solution algorithm, the input files, every tutorial and the FAQ, and it embeds
the generated documentation of the source code. It is built with Doxygen and
[m.css](https://mcss.mosra.cz/):

```bash
cd doc
./Allwmake
# then open mcssout/html/index.html
```

The build needs `doxygen`, `python3` with `jinja2` and `Pygments`, a working
LaTeX installation (`latex` and `dvisvgm`, used to render the equations) and
network access for the first clone of m.css. See `doc/install.doc` for the
details.

The manual is rebuilt by the `Generate_Doc` GitHub Actions workflow on every
push to `develop` and published at
<https://cyrillebonamy.github.io/sedInterFoam/> (the `gh-pages` branch).

## Developers

*   Antoine Mathieu
*   Cyrille Bonamy
*   Yeulwoo Kim
*   Tian-Jian Hsu
*   Julien Chauchat

## Acknowledgements

[OpenFOAM](https://www.openfoam.com) is the free, open source CFD software
developed primarily by OpenCFD Ltd since 2004. The OpenFOAM trademark is owned
by OpenCFD Ltd.
