# Changelog

Revision history of the sedInterFoam solver and repository.

## 2026 — Lot F: correctPhi + topology-changing AMI (mixing tank)

- **ALE relative-flux bookkeeping.** Inside the PIMPLE loop, on a changing mesh
  with `correctPhi yes` (`system/fvSolution`), `sedInterFoam.C` now re-evaluates
  the phase velocity walls (`Us`/`Uf.correctBoundaryConditions()`), rebuilds the
  derived mixture field `U = alphas*Us + alphaf*Uf`, reconstructs the absolute
  flux `phi = fvc::flux(U)`, projects it with the new `solver/correctPhi.H`
  (pimpleFoam-style `CorrectPhi` with `rAUf` in `dimTime/dimDensity`, plus
  `continuityErrs.H`) and finally `fvc::makeRelative(phi, U)`. At the end of
  the pressure-velocity corrector, `pU/pEqn.H` makes `phi`, `phis`, `phif`
  relative to the mesh motion for the transport equations. All three calls are
  no-ops on static meshes. Rationale: `U` is a derived field whose
  `calculated` walls do not re-evaluate themselves after an AMI face-splitting
  topology change, so without this the reconstructed absolute flux carries a
  stale wall velocity and `adjustPhi` fails identically on any mesh resolution.
  Full discussion in `docs/README-LotF.md`.
- **New CI tutorial `laminar/mixerAMI2D`.** 2D mixing tank (256 cells), rotor
  cellZone `rotor` (hub → AMI rim, r = 0.06 m) rotating at ω = 6.2832 rad/s
  (`solidBody` + `rotatingMotion`), two zero-thickness radial impeller blades,
  sliding `cyclicAMI` (`noOrdering`, `moveFaceCentres yes`) with face-splitting
  topology changes triggered by `dynamicMotionSolverFvMeshAMI`. Walls use
  `movingWallVelocity`, `correctPhi yes` in `fvSolution`, `"pcorr.*"` and `ps`
  added to the solver regex list. `system/makeBlockMeshDict.py` regenerates the
  committed `system/blockMeshDict`. Short CI run via `system/controlDict_CI`
  (end time 0.05 s). Added to the CI test matrix and to
  `tutorials/Py/runAlltutorials.py`.
- `solver/Make/options` unchanged: in v2606 `dynamicMotionSolverFvMeshAMI`
  sets `changeTopology()` internally so no `createAMIFaces` keyword is needed
  in `blockMeshDict`.

Validated under OpenFOAM v2606: builds with and without waves2Foam, the four
static CI cases stay bit-for-bit identical to the Lot E binary, and the 2 s
full-length `mixerAMI2D` run (429 adaptive time steps) reaches `End` with no
`nan`/`inf`, no `FOAM FATAL`, relative-frame Courant numbers ≤ 0.12 and
mass-in ≈ mass-out.

## 2026 — Lot E: dynamic (moving-mesh) support

- **Moving mesh support.** `createDynamicFvMesh.H` replaces `createMesh.H` and
  `createDyMControls.H` replaces `createControl.H` (adding `correctPhi`,
  `checkMeshCourantNo` and `moveMeshOuterCorrectors`, read from
  `system/fvSolution`). Inside the PIMPLE loop the mesh is updated with
  `mesh.controlledUpdate()` before the gamma equation; on a changing mesh the
  gravity potential `gh`/`ghf` is recomputed as `gravity & mesh.C()`/`Cf()`,
  with the waves2Foam `referencePoint` variant kept behind `-DWITH_WAVES2FOAM`
  and the optional mesh-Courant check. The scope is **morphing only** (no
  topology change, no AMI): the Euler ddt scheme keeps the fluxes ALE-consistent
  through the volume change terms (`Vsc0()/Vsc()`), so no
  `makeRelative`/`meshPhi` bookkeeping is required. `readTimeControls.H` was
  removed from `readTwoPhaseEulerFoamControls.H` (the time controls are now
  declared once by `createTimeControls.H`, pulled in by `createDyMControls.H`).
- **Libraries.** `-ldynamicFvMesh -ldynamicMesh -lfvMotionSolvers` added to
  `solver/Make/options`.
- **New tutorial `laminar/sloshingTank`.** 2D tank (1 m × 0.4 m, 1000 cells)
  sloshing under a rigid horizontal sway of the whole domain
  (`dynamicMotionSolverFvMesh` + `solidBody` + `oscillatingLinearMotion`,
  amplitude 0.01 m, ω = 2 rad/s), walls set to `movingWallVelocity`,
  `correctPhi no` in `system/fvSolution`. Added to the CI test matrix (short
  run via `system/controlDict_CI`, end time 0.1 s) and to
  `tutorials/Py/runAlltutorials.py`.

Validated under OpenFOAM v2606: builds with and without waves2Foam, the four
static CI cases stay bit-for-bit identical to the Lot C/D reference, and the
sloshingTank tutorial runs to `End` with both binaries.

## 2026 — Lot D: technical debt, build, documentation

- **waves2Foam made optional at compile time.** The wave-generation and
  relaxation zone code (`readWaveProperties.H`, `relaxationZone`, the `waves`
  switch, the `gh` redefinition with `referencePoint`, `relaxing.correct()`)
  is now guarded by `-DWITH_WAVES2FOAM`, and the waves2Foam/GSL `-I`/`-l`
  flags in `solver/Make/options` are only added when the waves2Foam
  environment (`WAVES_SRC`) is sourced. The solver builds and runs `damBreak`
  without waves2Foam installed.
- **`solver/createFields.H` split** into `createPhaseFields.H` (phases and
  fractions), `createMixingFields.H` (`muf`, `nuf`, `rhof`, `rho`) and
  `createClosureFields.H` (gh, pressure, relaxation zone). Statement order is
  unchanged (validated bit-for-bit against the pre-split build).
- **OpenFOAM version detection fixed.** `solver/Allwmake` no longer truncates
  the API number to 3 characters (`2606` was shipped as `260`); the full
  number is exported as `OF_VERSION`/`-DOFVERSION`. The modern
  `p_rghEqn::solve()` branch (`#if OFVERSION >= 700` in `solver/pU/pEqn.H`)
  was evaluated but **diverged bit-for-bit** from the classic call on the
  `damBreak` CI case (the no-argument `solve()` ignores the `p_rghFinal`
  solver dictionary, `relTol 0`, selected on the final PIMPLE inner
  iteration). The version guard was therefore removed and the classic
  `solve(mesh.solver(p_rgh.select(pimple.finalInnerIter())))` call is kept,
  documented, for bit-for-bit reproducibility (all 4 CI cases validated).
- **`tutorials/Py/runAlltutorials.py` rewritten**: `subprocess.run(..., cwd=)`
  instead of cumulative `os.chdir`, actions `run`/`check`/`clean`, caseList
  covering all 7 tutorials, and the same assertions as the CI test job.
- `.gitignore` added for OpenFOAM build and run artefacts; committed
  `__pycache__/*.pyc` files removed.
- `TurbulenceModels/Allwmake`: dead `wallFunctions` block removed.

## 2013–2023 — solver change log (historical)

1. Remove the cutting off of granular temperature at low concentration
   (previously, the granular temperature is set to zero when the sediment
   concentration is lower than 5e-4), in this way, the stability of the
   kinetic theory is improved. However, in order to bound the granular
   temperature, the viscosity model is switched to Syalmal, and the
   conductivity model is also switched to Syalmal.

2. Incorporate the momentum predictor option, so that it can be switched on
   or off in the `system/fvSolution`. The momentum predictor is found to give
   a better convergence for some cases. If it causes any instability, turning
   it off will solve the problem.

3. The vertical velocity oscillation is resolved by improving the
   velocity-pressure coupling.

4. The B value in the turbulence modulation model is calibrated to be 0.22,
   and it is calibrated using experiment data of Sumer et al. (1996).
