# Lot F: correctPhi + topology-changing AMI (mixing tank)

This note documents the dynamic-mesh extensions added in Lot F on top of the
Lot E **morphing-only** moving-mesh support. Scope: pressure correction on a
closed, rotating 2D mixing tank whose rotor/stator interface is a sliding
`cyclicAMI` undergoing **face-splitting topology changes** every time step.

Reference implementation for the in-loop pattern: the OpenFOAM v2606 pimpleFoam
`correctPhi.H`/`CorrectPhi` and the stock
`mixerVesselAMI2D-topologyChange` tutorial.

## 1. ALE relative-flux bookkeeping

A moving-mesh solver must solve the transport equations with fluxes **relative
to the mesh motion** (φ = φ_abs − φ_mesh), otherwise material is swept through
the mesh faces that move with the solid boundaries. Two places in the solver do
this:

- `solver/sedInterFoam.C` (after `mesh.controlledUpdate()`, gated on
  `mesh.changing() && correctPhi`):

  1. re-evaluate the phase velocity walls (`Us`/`Uf` are the *real* fields with
     physical BCs, `movingWallVelocity`);
  2. rebuild the derived mixture field `U = alphas*Us + alphaf*Uf` — its walls
     are `calculated` and do **not** re-evaluate themselves on a changed mesh;
  3. reconstruct the absolute flux `phi = fvc::flux(U)` — after a topology
     change the pre-existing mesh surface fluxes are not conserved (faces are
     split and their owners/neighbours renumbered), so they cannot be recycled;
  4. project it with `#include "correctPhi.H"` (pressure Poisson correction for
     closed domains, see §3);
  5. `fvc::makeRelative(phi, U)` — back to the ALE-relative flux used by the
     transport equations. On a static mesh it is a no-op.

  Why the phase fields must be re-evaluated *before* `fvc::flux(U)` is the
  subtle point: pimpleFoam obtains the equivalent by calling `correctUphiBCs`
  inside `CorrectPhi` for *its* `U` (which carries `movingWallVelocity`). Here
  `U` is a derived field with `calculated` walls, so stale boundary values (the
  wall face-areas/face-velocities change when the AMI faces are split) would be
  fluxed, producing a fixed inflow/outflow imbalance across *any* mesh
  resolution and failing `adjustPhi`.

- `solver/pU/pEqn.H` (end of the velocity/pressure corrector, after
  `UsUfLimiter.H`): `fvc::makeRelative` on `phi`, `phis`, `phif`. This keeps the
  phase fluxes ALE-relative for `gammaEqn.H`/`alphaEqn.H` on the next time
  step. `dive(phi)` and friends stay mesh-motion consistent. No-op on static
  meshes.

## 2. Geometric conservation (GCL)

`fvc::makeRelative(phi, U)` subtracts the mesh-motion flux
(`phi = phi - fvc::meshPhi(U)`), and `fvc::meshPhi` is consistent with the
volume change of each cell through the morphing terms (`Vsc0`/`Vsc` of the
`dynamicMotionSolverFvMesh`). The GCL is therefore satisfied by construction
for the morphing part: with all walls and the rotor moving rigidly there is no
net flux normal to the solid interfaces in the relative frame.

For the **sliding AMI** the topology change is handled by the
`dynamicMotionSolverFvMeshAMI` motion solver: since v2606 it sets
`changeTopology()` internally, which triggers the face-splitting
(corresponding to `createAMIFaces` in older releases) every time the rotor ring
moves past the sector boundaries of the stator ring. On the `cyclicAMI`
patches we set `moveFaceCentres yes` so the AMI interpolation centres are
recomputed after each topology change, and `transform noOrdering`.

## 3. Pressure correction on a closed domain

On a closed tank (`adjustPhi` has no outflow patch to drain a residual
imbalance) the projection call is

```
CorrectPhi
(
    U, phi, p_rgh,
    dimensionedScalar(rAUf, dimTime/dimDensity, 1),
    geometricZeroField(),
    pimple
);
```

i.e. the pimpleFoam formulation with `rAUf` in absolute dimensions (the
`rho`-scaled variant is only needed for the wave cases). `correctPhi.H` then
reports `time step continuity errors`. The switch lives in
`system/fvSolution.PIMPLE` (`correctPhi yes`; `moveMeshOuterCorrectors no` so
the mesh is updated once per PIMPLE loop iteration set, before the gamma
equation — `nOuterCorrectors 2`).

## 4. Tutorial: `laminar/mixerAMI2D`

2D mixing tank (z-empty slab), 256 cells:
- rotor cellZone `rotor` from hub (r = 0.02 m) to AMI rim (r = 0.06 m), driven
  by `solidBody` + `rotatingMotion` (ω = 6.2832 rad/s); two radial zero-
  thickness impeller blades at 0° and 180° (duplicated-coincident-vertex
  blockMesh trick);
- stator annulus r ∈ [0.06, 0.10] m;
- sliding `cyclicAMI` at r = 0.06 m (AMI1 rotor side / AMI2 stator side);
- hub, impeller and tank wall in `movingWallVelocity`, `front`/`back` empty;
- `correctPhi yes` in `system/fvSolution`, with `"pcorr.*"` and `ps` added to
  the solver regex list (the granular-rehology `ps` field is solved by a
  copy-named equation `ps_new_value`, which resolves to `mesh.solver("ps")`;
  in this all-liquid case kinetic theory is off and the granular rheology path
  is active).

`system/makeBlockMeshDict.py` regenerates `system/blockMeshDict` (committed so
`./Allrun` only needs `blockMesh`). CI runs the short `system/controlDict_CI`
(end time 0.05 s, Δt = 1e-3 s).

## 5. Stability notes

- **What failed without the fix.** `adjustPhi` aborted in `CorrectPhi` with
  *"Continuity error cannot be removed"* at the second PIMPLE time step for two
  different mesh resolutions with *identical* mass-in/mass-out (1.29e-6 m³/s
  against 7.17e-9 m³/s): the imbalance was a systematic staleness of the
  `movingWallVelocity` boundary flux after the AMI topology change, not a
  resolution or AMI-weight issue (patch source weights stay ≈1).
- **With the fix**, mass-in ≈ mass-out up to machine/precision level, the
  pcorr GAMG residual drops (|residual| < 1e-2, 3 iter), `time step continuity
  errors` are ~1e-4 and the full 2 s run (429 time steps, adaptive Δt, Co ≤ 1)
  finishes with `End`, no `nan`/`inf`, no `FOAM FATAL`, and the relative-frame
  Courant numbers stay ≤ ~0.12.
- The fix is bit-for-bit neutral on static meshes: the new code paths are gated
  on `mesh.changing()` / are no-ops, and the four static CI cases reproduce
  exactly the Lot E binary output.
