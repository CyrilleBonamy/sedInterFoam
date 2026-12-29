# Changelog

Revision history of the sedInterFoam solver and repository.

## 2026 — Lot J: conservation of the water in the bed, cells without sand

Options of `constant/twophaseRASProperties`, all off by default. Without
them the ten CI cases are bit-for-bit those of Lot I.

- **`gammaConservative on`: the volume of water is conserved.** `gammaEqn.H`
  conserves the water only where the porosity is uniform. At the surface of the
  bed, `alphaf` jumps from 1 to 0.4 and water was created there. The new
  `gammaEqnConservative.H` solves for `alphaf*gamma`, with the flux of fluid
  given by `alphaEqn.H`, which is then solved first. Without sediment the two
  forms give the same result (1e-6 on `gamma` in `damBreak` and
  `sloshingTank`). This explains the drift left open in Lots H and I.

  | change of the volume of water | off | on |
  |---|---|---|
  | `pistonBeachRunup`, 10 s | +0.39 % | -0.001 % |
  | `pistonBeachBreaking`, 14 s | +0.018 % | -0.0002 % |
  | 1:6 beach of light grains (3 mm, 1380 kg/m3), 25 s | +1.8 % | < 0.01 % |

- **`alphaConvection on` and `alphasEmpty 1e-4`: the cells without sand no longer
  disturb the bed.** The momentum equation of the sand is written per unit of
  `alphas`. In a cell without sand, its velocity has no meaning, but the solver
  still lets it fall (7.8 m/s after 1 s for grains of 3 mm in the air), and the
  convection term brought this velocity into the surface of the bed.
  `alphaConvection` weights the convection by `alphas`; `alphasEmpty` ties the
  velocity of the sand to that of the fluid where `alphas < alphasEmpty`, within
  `tauEmpty` (1e-4 s). They must be used together: with `alphaConvection` alone
  the 1:6 beach diverges at 0.4 s. They were tested with
  `div((rho*phi.solid),U.solid) Gauss limitedLinearV 1;`.
- **`pistonBeachRunup` runs 10 s with the wave without the layers D, E and F**
  with these options (it failed after 1.5 s). The dry sand then creeps at
  2 mm/s, against 1.3 mm/s at most with the layers. The tutorial is unchanged.
- **`alphaConvection` and `bedLock` (layer E) exclude each other**: together they
  create sand (+2.3 % in 5 s). The solver stops with an error.
- **`directSolidFlux on`: sand at rest is no longer moved by the seepage.**
  `alphaEqn.H` writes the flux of sand as `phi*alphas + phir*(1 - alphas)*alphas`.
  It is `phis*alphas` only if `alphas` is interpolated in the same way in the two
  terms, which is not the case at the surface of the bed: the water flowing in the
  bed moved sand whose velocity was zero. The option uses `phis*alphas`.

  | change of the bed, piston at rest | off | on |
  |---|---|---|
  | 1:6 beach of light grains, 8 s | -2.4/+3.1 cm | -0.7/+0.2 cm |
  | `pistonBeach`, 5 s | -0.30/+0.29 cm | -0.11/+0.09 cm |

  With it, `alpha.solid` changes by up to 0.005 in `1DSheetFlow` and 0.003 in
  `1DBedLoad` (CI length). On an emerged beach, use it with `alphaConvection`:
  without it and without the layers D, E and F, `pistonBeachRunup` is lost.
- **`laminar/sloshingTank`: flat initial surface.** The water was initialised
  below `y = 0.25`, the centre of a row of cells: rounding decided which cells
  were filled, and the ragged surface set the water in motion at 0.5 m/s even in
  a tank at rest. The limit is now `y = 0.26`, on a face (4e-5 m/s at rest,
  3 cm/s with the sway, at 0.1 s). The results of this CI case change.
- **Known limits.** Without `directSolidFlux`, a beach at rest changes at the water
  line: a step of -2.6/+2.9 cm in 10 s on the 1:6 beach. With it, the thin tip of
  the bed, at the foot of the beach, still spreads on the floor.

## 2026 — Lot I: a sand beach that holds

- **Missing term in the momentum equation of the sand.** With
  `p = p_rgh + rhof*gh`, the pressure force of both phases contains
  `-gh*grad(rhof)`. The term was only in the fluid (`phiDragf`); it is now also
  in `phiDrags` (`pU/pEqn.H`). It is zero away from the water/air interface.
  Without it, the sand was lifted at the water table, `p_rgh` under an emerged
  beach was 2000 to 6000 Pa instead of 7350 Pa, and a wave threw sand into the
  air.
- **`nuMax 1e2` in the three beach tutorials** (1 m2/s before). `nuMax` bounds
  the Coulomb friction, written as a viscosity. With 1 m2/s the bed flowed down
  a 1:8 slope at about 1 cm/s; this had been attributed to a lack of static
  friction in the Johnson-Jackson closure. The default is unchanged (1 m2/s).
- **Results.**

  | change of the bed | before | after |
  |---|---|---|
  | `pistonBeach`, 20 s | -6.1/+6.4 cm | -1.6/+0.2 cm |
  | `pistonBeachBreaking`, 14 s | -8.3/+9.4 cm | -1.9/+1.3 cm |
  | `pistonBeachRunup`, emerged part, 5 s, piston at rest | -8.0 cm | -1.8/+0.5 cm |

  `pistonBeachRunup` now also runs with `maxCo 0.5` (failed at 7.4 s) and on a
  mesh refined by 2 (failed at 0.75 s); its volume of water rises by 0.4 %
  instead of 1.3 % (cause found in Lot J).
- **`pistonBeachBreaking` no longer throws sand into the air**, with the
  airborne-sediment closure on or off: the plume came from the missing term. The
  comparisons of the closure on and off published for this case are void. See
  §2.2 of `docs/solidphase_in_air.md`.
- **Validation.** The eight CI cases run. Except in `pistonBeach`, whose
  `nuMax` has changed, `alpha.solid` changes by less than 2e-7, `U.fluid` by
  less than 3e-6 m/s and `p_rgh` by less than 2e-5 Pa; `U.solid` changes in
  cells without sand at the interface. The results are therefore no longer
  bit-for-bit those of Lot H.

## 2026 — Lot H: absolute fluxes on a moving mesh, `fvOptions` on `U.fluid`

- **Volume conservation on a moving mesh.** `phi`, `phis` and `phif` are stored
  relative to the mesh motion. They were used as such in the divergences of a
  velocity (`gammaEqn.H`, `DDtU.H`, `pU/UEqns.H`, granular rheology, kinetic
  theory, `twophasekEpsilon`, `twophasekOmega`), which created or destroyed
  water in the cells squeezed by a wave maker, and as old-time fluxes in
  `fvc::ddtCorr`. Now:
  - `sedInterFoam.C` makes the fluxes absolute before the time is incremented,
    and relative again after the mesh update;
  - `pU/pEqn.H` solves for the absolute fluxes;
  - every divergence of a velocity is `fvc::div(fvc::absolute(phi, U))`.

  `phi` is only converted with `correctPhi yes`. All the calls are no-ops on a
  static mesh. See "Absolute and relative fluxes" in `doc/algorithm.doc`.
- **`fvOptions` on the fluid momentum.** A source with `UNames (U.fluid);` is
  now applied in `pU/UEqns.H` (porous beach, for instance). See
  `doc/input.doc`.
- **New CI tutorial `laminar/pistonPorousBeach`**: wave flume with a piston and
  a porous beach, no sediment. Incident wave 3.98 cm (theory 3.99 cm),
  reflection 1 %, volume of water constant to 6e-6.
- **Validation.**
  - `1DBedLoad`, `1DSedim`, `damBreak` and `1DSheetFlow` (static mesh) are
    bit-for-bit unchanged.
  - 25 s flume driven by a measured piston motion, no sediment, against
    `interFoam` with the same mesh, schemes and time step (2 ms): RMS
    difference on 7 gauges 0.02 cm for a 7 cm wave (0.21 cm before); volume of
    water constant to 2e-5 (-0.86 % before).
  - `pistonBeach`, 20 s: volume of water +0.0006 % (+0.78 % before),
    `max(alpha.water)` 1.000 (1.097 before).
  - `pistonBeachBreaking`, 14 s: volume of water +0.045 % (+3.6 % before),
    `max(alpha.water)` 1.000 (1.23 before).
- **`laminar/pistonBeach` revised.** The published incident wave (11.4 cm) was
  amplified by the water created at the paddle. It is 7.3 cm with the fix and
  the former `maxDeltaT 0.005`, and 8.5 cm with `maxDeltaT 0.0025`, now used
  (theory: 10 cm). The bed change published as a wave-driven erosion is the
  slumping of the slope: it is the same with the piston at rest.
- **`laminar/pistonBeachRunup` now runs with `maxCo 0.25`** (0.5 before). With
  the fix and `maxCo 0.5` it fails at 7.4 s in the emerged bed; with 0.2, 0.25
  or 0.3 it runs to 14 s. The failure at 11.95 s at the wave maker (Lot G,
  "known limit") is gone.
- **Known limits** (much reduced by Lot I). The volume of water still rises by 1.3 % in 10 s in
  `pistonBeachRunup` (cause found in Lot J), which also fails at 0.75 s when its mesh
  is refined by 2. A restarted run differs slightly from a
  continuous one; this is older than the present change.

## 2026 — Lot G: emerged dry-bed closure for `pistonBeachRunup` (bedLock + bedSupport)

- **Two new closure layers, both gated by dictionary switches `off` by default**
  (reference/CI runs bit-for-bit unchanged; only the new
  `laminar/pistonBeachRunup` tutorial turns them on):
  - **Layer E — `bedLock`** (`solver/alphaEqn.H`, `solver/pU/pEqn.H`):
    cinematic freeze of the emerged dry dense cells: after the pressure
    correction `Us *= (1 - bedLockMask)` and in the alpha solve
    `alphas = (1-mask)*alphas + mask*alphas.oldTime()` while
    `mag(Us) < bedLockUsMag`. The mask is
    `(1-airborne)*pos(alphas - alphasMinFriction)*pos(bedLockUsMag - mag(Us))`
    — identically zero when `airborneSediment` is off (airborne = 1
    everywhere) or under water. `bedLockUsMag` is a dictionary value (default
    1e-4 m/s; the validated config uses 0.1 m/s: the measured J-J dry-slope
    creep is 3-30 mm/s, ~100× above the naive default, so the mask never
    armed and the dry corner ratcheted to `alphasMax` in ~0.2 s → FPE; 0.1 m/s
    stays ~2 orders below the wave/swash speed so the mask releases when the
    surf genuinely moves the bed).
  - **Layer F — `bedSupport`** (`solver/callGranularStress.H`):
    depth-resolved hydrostatic bed support floor, re-armed at every closure
    call on every packed cell (wet or dry):
    `pff = max(pff, aRef (rhoS - rhoW) g hWet + aRef rhoS g hDry)` — the exact
    static column target of the runup init (`0_org/alpha.solid`, mirrored
    geometry, aRef 0.60, swl split 0.75, gravity read from `readGravity.H` /
    `constant/g`). Exactly zero when the switch is off.
- **Why the pair.** Every single-layer closure dies at ~0.18 s whatever the
  dominant site: the dry 1:8 slope creeps in shear (a scalar pressure floor
  cannot hold tangential load; J-J has no static-friction branch) and the deep
  SUBMERGED shore column (`gamma = 1`, outside the dry mask) drains its ~7 %
  init hydrostatic deficit into compaction → `alphasMax` → `pff` saturates its
  clamped 1e-3 denominator (~1.4e10 Pa) → FPE. E removes the dry-slope shear
  DOF, F tops up the submerged column near `alphasMax` — complementary, no
  overlap.
- **New tutorial `laminar/pistonBeachRunup`** committed (emerged 1:8 beach,
  dry/saturated hydrostatic init, all closure flags on, `endTime 11.5 s`).
- **Validation (OAR besteffort, staged binary 2026-12-14, journal runs in
  `oar_revalidate/`)**: stress bench `diag_L34u` (0.6 s, write 0.02 s,
  `pffDryMin 0` to isolate the pair) = clean exit, `max(alphas) = 0.6209`
  constant (≪ 0.635), mass 1.2920 → 1.2900 (−0.16 %), max |Us| on the bed
  0.2-0.7 m/s (no flush). Full pipeline `rv_pbb_runup_L34_full` (794287 then
  794299 recadré): runup **on** holds through **11.5 s — 8 runup cycles** with
  the bed intact at every criterion (max alphas 0.6209, mass −0.2 %, zero
  gamma>1 on the beach, max pff 5.5e7 Pa ≪ saturation); runup **off** falls
  back to the expected ill-posed 0.18 s crash (guarded); the submerged rvo
  off/on pair (14 s) reproduces the doc §2.2 numbers unchanged (6 vs 13
  air-pure cells, probe 4.0e-3 vs 5.0e-3) — bit-identity of the closure on
  the submerged fixture.
- **Known limit (documented, couche G)**: beyond ~12 s the runup hits the
  single-interface VOF limiter in the wave-maker zone (`x < 3`) — FPE at
  11.9514 s in the gamma MULES correction, max gamma 1.19; that gamma>1
  population is chronic and pre-existing (the submerged rvo-off fixture, all
  switches off, shows the same max gamma 1.197 and completes 14 s) — an
  interface-model limit, not a failure of the granular closure.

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
