Tutorial (negative): plunging breaker projecting sand into the air
==================================================================

A 10 m wave flume with the 1:8 sand beach sitting **right in front of the
paddle**: toe at `x = 3 m` (`y = 0.16 m`), crest at `y = 0.68 m` under the
0.75 m still water level, i.e. only 0.07 m of water above the crest.  The
piston stroke is doubled with respect to the reference `pistonBeach` case
(`H = 0.20 m` instead of `0.10 m`), and because the beach is only 3 m away the
cnoidal front arrives fresh.  On the 1:8 slope the local water depth drops to
0.07 m at the crest, so `H/h > 1` there (measured `H ~ 0.10 m` over
`h = 0.07 m`, far above the breaking limit ~ 0.5): the wave breaks and
overtops the submerged crest, projecting a water-sand mixture up the slope and
into the air.  The sand is a fine 0.25 mm sediment, easily entrained.

Why the beach is not at the far end of the flume: measured in a 20 m flume
(the `pistonBeach` layout), the same wave loses more than half its height over
a 15 m approach and reaches a distant beach with H ~ 0.06-0.08 m (H/h ~ 0.35
over the crest) -- below the breaking criterion, so the sand never leaves the
bed and the case demonstrates nothing.  The tutorial therefore places the
beach in the first few metres, where the wave is still fresh.

This case is the **test bench for the airborne-sediment closure** described in
[`docs/solidphase_in_air.md`](../../../docs/solidphase_in_air.md).

What the airborne-sediment closure does
---------------------------------------

All three layers are switched on by the entries added to
`constant/twophaseRASProperties`:

```cpp
airborneSediment    on;
gammaAir            1e-3;
gammaAirUpper       1e-2;
```

- **Layer A — airborne detection**: a field `airborne = smoothstep(gamma,
  gammaAir, gammaAirUpper)`: `1` in the water column, `0` in pure air, with a
  continuous smooth transfer across the free surface (no hard jump).
- **Layer B — carrier-phase drag**: for airborne cells the drag laws see the
  properties of the gas (`rhofEff = airborne*rhof + (1-airborne)*rhog`, same
  for `nufEff`). A flying grain falls at its true terminal velocity in air
  (several m/s) and the panache is transported by the gas.
- **Layer C — relax the contact pressure in flight**: in
  `solver/callGranularStress.H`, `pff *= max(airborne, pos(alphas -
  alphasMinFriction))`; the contact pressure (and the derived `nuFrs`) is
  relaxed for dilute grains in flight (the real airborne plume, and any cell
  that is not yet packed above the Johnson-Jackson activation threshold) and
  re-armed smoothly when the grains re-enter the water. The existing
  `packingLimiter` then caps `alpha` and redistributes the surplus laterally,
  exactly as it already does for a wet bed. With the flag off `airborne = 1`
  and the mask reduces to `pos(alphas - alphasMinFriction)`, which is 1
  wherever `pff` is active (it vanishes below the threshold anyway), so the
  reference runs stay bit-for-bit unchanged.

Everything is **off by default** in the rest of the repository: the CI and the
reference cases behave bit-for-bit as before. Only this case sets the flag on.

Run it
------

```bash
./Allclean && ./Allrun                 # serial, 14 s of physical time: ~30 min
./Allclean && ./Allrun -parallel       # 4 subdomains: ~8 min
```

Short smoke test (like the CI one of `pistonBeach`):

```bash
cp -f system/controlDict_CI system/controlDict
./Allclean && ./Allrun
```

What to check
-------------

- the run goes to `endTime` without `FOAM FATAL` and without `NaN`;
- `max(pff)` stays bounded at the water/bed contact (~ kPa in equilibrium,
  transient peaks during impact are expected but must not diverge);
- `alpha.solid <= alphasMax` everywhere (`packingLimiter` active at the
  splash-down);
- the sediment mass is conserved (integral of `alpha.solid` over the domain,
  up to the mesh motion truncation);
- **the airborne plume**: cells with `gamma <= gammaAir` (pure air, the
  solver's airborne criterion) that carry sand, just above the crest
  (`x ~ 5.5-6.5 m`, `y ~ 0.75-0.9 m`), visible in `Us`, `alpha.solid` and
  `gamma`.  Switching the closure off (remove the three entries from
  `constant/twophaseRASProperties`) keeps the run stable too (`alpha.solid`
  and `max(pff)` tracks barely change).  The plume is small: at most 3 cells
  of pure air carry sand at the same time, with or without the closure, and
  `alpha.solid` there reaches 3.0e-3 with `on` against 1.5e-3 with `off`.
  Section 2.2 of `docs/solidphase_in_air.md` details the measurement, and
  explains why the plume was larger (13 and 6 cells) before the absolute-flux
  fix;
- **the volume of water**: constant to 0.05 % over the 14 s.

Status: **manual, deliberately not in the CI** (`build.yml` only lists
`laminar/pistonBeach`).  This case is the experimental test bench for the
airborne-sediment closure, and its whole point is the sand-in-air plume that
a `pistonBeach`-size case never produces.
