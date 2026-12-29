Tutorial: breaker over a submerged beach (airborne-sediment closure)
====================================================================

> **No sand reaches the air any more in this case.**  The case was built to
> throw a sand plume into the air.  That plume came from a missing term in the
> momentum equation of the sand at the water/air interface
> (`solver/pU/pEqn.H`, Lot I of `docs/CHANGELOG.md`).  With the term, no cell of
> pure air carries sand during the 14 s, with the closure on or off.  The case
> is still a breaker over a sand bed, but it no longer exercises the closure.

A 10 m wave flume with the 1:8 sand beach sitting **right in front of the
paddle**: toe at `x = 3 m` (`y = 0.16 m`), crest at `y = 0.68 m` under the
0.75 m still water level, i.e. only 0.07 m of water above the crest.  The
piston stroke is doubled with respect to the reference `pistonBeach` case
(`H = 0.20 m` instead of `0.10 m`), and because the beach is only 3 m away the
cnoidal front arrives fresh.  On the 1:8 slope the local water depth drops to
0.07 m at the crest, so `H/h > 1` there (measured `H ~ 0.10 m` over
`h = 0.07 m`, far above the breaking limit ~ 0.5): the wave breaks and
overtops the submerged crest.  The sand is a fine 0.25 mm sediment, easily entrained.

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
- **no sand in the air**: no cell with `gamma <= gammaAir` (pure air, the
  solver's airborne criterion) and `alpha.solid > 1e-4`.  Section 2.2 of
  `docs/solidphase_in_air.md` gives the history of this measurement;
- **the beach holds**: the bed changes by -1.9/+1.3 cm in 14 s, i.e. one cell
  (-8.3/+9.4 cm with the former `nuMax 1e0`);
- **the volume of water**: constant to 0.02 % over the 14 s.

Status: **manual, deliberately not in the CI** (`build.yml` only lists
`laminar/pistonBeach`).  This case is the experimental test bench for the
airborne-sediment closure; a higher wave or a finer mesh is needed to throw
sand into the air.
