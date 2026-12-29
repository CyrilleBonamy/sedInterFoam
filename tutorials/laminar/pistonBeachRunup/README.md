Tutorial (negative): plunging breaker on an emerged beach (real run-up)
=======================================================================

A 10 m wave flume with the 1:8 sand beach **running continuously from the toe
to the top of the domain**: toe at `x = 3 m` (`y = 0.16 m`), bed surface
`y = 0.16 + (x-3)/8`, i.e. `y = 1.035 m` at the outlet (`x = 10 m`, top of the
domain `1.20 m`).  There is **no crest and no plateau**: unlike
[`pistonBeachBreaking`](../pistonBeachBreaking/) the slope keeps rising, crosses
the 0.75 m still water level at `x = 7.72 m`, and **emerges** — the last 2.3 m
of beach is dry (air above the bed).  The piston stroke is doubled with respect
to the reference `pistonBeach` case (`H = 0.20 m` instead of `0.10 m`), and
because the beach sits right in front of the paddle the cnoidal front arrives
fresh.  On the submerged part of the slope the local depth `h -> 0` toward the
shoreline, so `H/h` grows beyond the breaking limit (~ 0.5): the wave **shoals
and breaks right at the waterline**, then the bore runs up the dry slope — a
real surf breaker, not the overtopping of a submerged crest.  The run-up and
splash throw a water-sand mixture into the air on the dry beach.  The sand is a
fine 0.25 mm sediment, easily entrained.

Why the beach is not at the far end of the flume: measured in a 20 m flume
(the `pistonBeach` layout), the same wave loses more than half its height over
a 15 m approach and reaches a distant beach with H ~ 0.06-0.08 m (H/h ~ 0.35
over the crest) -- below the breaking criterion, so the sand never leaves the
bed and the case demonstrates nothing.  The tutorial therefore places the
beach in the first few metres, where the wave is still fresh.

This case is the **emerged extension** of
[`pistonBeachBreaking`](../pistonBeachBreaking/): same flume, same paddle, same
sediment, but the beach emerges instead of staying submerged, giving a genuine
breaker + run-up (perspective D of
[`docs/solidphase_in_air.md`](../../../docs/solidphase_in_air.md)).  The bed is
initialised at its **dry/saturated hydrostatic equilibrium** (the column split
at the still water level), so the emerged beach is at rest from step one.

What the airborne-sediment closure does
---------------------------------------

All three layers are switched on by the entries added to
`constant/twophaseRASProperties`:

```cpp
airborneSediment    on;
gammaAir            1e-3;
gammaAirUpper       1e-2;
pffDryMin           600;
bedLock             true;
bedLockUsMag        [ 0 1 -1 0 0 0 0 ] 0.1;
bedSupport          true;
```

- **Layer A — airborne detection**: a field `airborne = smoothstep(gamma,
  gammaAir, gammaAirUpper)`: `1` in the water column, `0` in pure air, with a
  continuous smooth transfer across the free surface (no hard jump).
- **Layer B — carrier-phase drag**: for airborne cells the drag laws see the
  properties of the gas (`rhofEff = airborne*rhof + (1-airborne)*rhog`, same
  for `nufEff`). A flying grain falls at its true terminal velocity in air
  (several m/s) and the panache is transported by the gas.
- **Layer C — relax the contact pressure in flight, keep it for the packed
  dry bed**: in `solver/callGranularStress.H`,
  `pff *= max(airborne, pos(alphas - alphasMinFriction))`.  The contact
  pressure (and the derived `nuFrs`) is relaxed for dilute grains in flight
  (the real airborne plume) and re-armed smoothly when they re-enter the
  water.  A cell above the water table that is already **packed**
  (`alphas >= alphasMinFriction = 0.57`, the Johnson-Jackson activation
  threshold) keeps `pff`: the emerged beach is held by the same intergranular
  friction as a submerged bed instead of collapsing in free fall (see the
  dry/saturated equilibrium initialization of `0_org/alpha.solid`).
- **Layer C floor — static-friction regain for the dry slope** (`pffDryMin`):
  at the friction threshold the closure `pff` vanishes (the surface cells are
  only ~ rhoS.g.hCell above it), so the loose cells of a dry slope drain,
  pile up at its toe and compact the deep column past `alphasMax` (the v2
  crash at `t ~ 0.19 s`, identical with the flag on or off, before the wave
  even reaches the beach). `max(pff, pffDryMin*(1-airborne)*pos(alphas -
  alphasMinFriction))` restores a floor of the order of the weight of one cell
  (`rhoS.g.dy ~ 520 Pa`, 600 Pa here) to every dense dry cell — the panache
  stays masked (`pos = 0`), the submerged bed is untouched (`airborne = 1`),
  and with the flag off the term is exactly zero (bit-for-bit).
- **Layer E — cinematic freeze of the dry bed at rest** (`bedLock`,
  `solver/alphaEqn.H` + `solver/pU/pEqn.H`): a scalar pressure floor (Layer F)
  holds the *normal* load of the dry slope but not its *shear*.  When this
  layer was written, the 1:8 slope crept at 3-30 mm/s from `t = 0` and flushed
  in ~ 0.18 s, because `nuMax` capped the friction (see "Why the beach holds"
  below). `bedLock` freezes
  (`Us = 0`, `d(alphas)/dt = 0`) the emerged dry dense cells — `(1-airborne)
  pos(alphas - alphasMinFriction)` — while `mag(Us) < bedLockUsMag`, and
  releases the moment the wave/swash genuinely moves them. `bedLockUsMag 0.1`
  covers all measured creep with margin (> 3x) while staying ~ 2 orders below
  the wave speed (the naive 1e-4 default never armed and the dry corner
  ratcheted to `alphasMax` at `t ~ 0.2 s`, FPE).
- **Layer F — depth-resolved hydrostatic bed support floor** (`bedSupport`,
  `solver/callGranularStress.H`): `pff = max(pff, aRef (rhoS - rhoW) g hWet +
  aRef rhoS g hDry)` on every packed cell, wet or dry — the static column
  target of the init (`0_org/alpha.solid`), re-armed at every closure call.
  It holds the deep **submerged** shore column (`gamma = 1`, outside the
  Layer E mask) whose ~ 7 % init hydrostatic deficit was draining it into
  compaction — the crash ~ 0.18 s of every single-layer closure. Transient
  wave overloads push `pff` above the floor: the J-J dynamics respond
  normally. Exactly zero when the switch is off (bit-for-bit).

Everything is **off by default** in the rest of the repository: the CI and the
reference cases behave bit-for-bit as before. Only this case sets the flag on.

Why the beach holds
-------------------

A 1:8 slope (0.125) is well below the friction coefficient of the sand
(`muss = 0.32`): it must stay at rest.  Two things are needed for that:

- **`nuMax 1e2`** in `constant/transportProperties`.  The Coulomb friction is a
  viscosity, `muss pff/(rhos |D|)`, and `nuMax` is its upper bound.  With the
  former value, 1 m2/s, the bed was a very viscous fluid that flowed down the
  slope at about 1 cm/s;
- **the gradient of the fluid density in the momentum equation of the sand**
  (`solver/pU/pEqn.H`).  It was missing: at the water table the sand was lifted,
  and `p_rgh` under the emerged beach was 2000 to 6000 Pa instead of 7350 Pa.

| emerged beach (`x > 7.7 m`) | former solver, `nuMax 1e0` | this version, `nuMax 1e2` |
|---|---|---|
| change of the bed, 5 s with the piston at rest | -8.0 cm | -1.8/+0.5 cm |
| velocity of the packed bed (median), same run | 8 mm/s | 0.4 mm/s |

With the wave, the bed changes by -2.4/+3.2 cm in 14 s, for a cell of 2 cm.

The layers D (`pffDryMin`), E and F are still needed.  Without them the beach
also holds at rest, but with the wave the dry sand near the right wall packs up
to `alphasMax` and the solution is lost after 1.5 s.  Layer D alone does not
prevent it.

The options `alphaConvection on` and `alphasEmpty 1e-4` (`docs/CHANGELOG.md`,
Lot J) replace these layers: with the three layers off, the run reaches 10 s.
They cannot be combined with layer E (`bedLock`).

Run it
------

```bash
./Allclean && ./Allrun                 # serial, 11.5 s of physical time: ~25 min
./Allclean && ./Allrun -parallel       # 4 subdomains: ~10 min
```

`endTime 11.5 s` covers 8 full runup cycles; the run is also stable up to 14 s.
The time step and the mesh are no longer critical:

| run | duration | water | sand |
|---|---|---|---|
| `maxCo 0.25` (tutorial) | 14 s | +0.43 % | +0.11 % |
| `maxCo 0.5` | 14 s | +0.36 % | +0.09 % |
| mesh refined by 2 in both directions (46 080 cells) | 10 s | +0.32 % | +0.48 % |

Before the two corrections above, the case failed at 7.4 s with `maxCo 0.5` and
at 0.75 s on the refined mesh.  Some runs reached `endTime` after losing 90 % of
the water: check the volumes of water and sand (`postProcessing/volumes`), and
not only the end of the run.

Known limit: the volume of water rises by 0.4 % in 14 s, because the transport of
the water is not conservative at the surface of the bed.  With
`gammaConservative on;` in `constant/twophaseRASProperties` it is constant to
0.001 % (10 s).

Short smoke test (like the CI one of `pistonBeach`):

```bash
cp -f system/controlDict_CI system/controlDict
./Allclean && ./Allrun
```

Post-processing the plume
-------------------------

`plotPlume.py` renders the airborne sand plume at breaking from a finished
(serial or `reconstructPar`-ized) case with fluidfoam + matplotlib:

```bash
python3 plotPlume.py                         # plume peak (time chosen automatically)
python3 plotPlume.py . --time 11.5 --quiver  # forced instant + U.solid arrows
python3 plotPlume.py . --times 4.5 8.5 11.5  # multi-instant strip
```

By default the instant is the peak of the airborne plume mass
`sum(alpha.solid)` in the air (`gamma < 0.5`, `1e-4 <= alpha.solid <
alphasMinFriction = 0.57`). The image overlays the packed bed, the water
column, the plume on a log colour scale and the shoreline / free-surface
contours; it is written to `<case>_plume_t<T>.png` unless `--out` is given.

What to check
-------------

- the run goes to `endTime` without `FOAM FATAL` and without `NaN`;
- the wave breaks *on the slope* near the shoreline (`x ~ 7-8 m`): the free
  surface steepens, the front curls over and the bore runs up the dry bed;
- `max(pff)` stays bounded at the water/bed contact (~ kPa in equilibrium,
  transient peaks during impact are expected but must not diverge);
- `alpha.solid` stays bounded: transient packing at the splash-down must stay
  short of `alphasMax` (the contact pressure `pff ~ 1/(alphasMax-alpha)^5`
  diverges as it approaches);
- the sediment mass is conserved (integral of `alpha.solid` over the domain,
  up to the mesh motion truncation);
- **the airborne plume**: cells with `gamma <= gammaAir` (pure air, the
  solver's airborne criterion) that carry sand above the breaking zone,
  visible in `Us`, `alpha.solid` and `gamma` (protocol of §2.2 of
  `docs/solidphase_in_air.md`);
- **the flag is required here, unlike `pistonBeachBreaking`**: without the
  closure the emerged dry slope is ill-posed — the singular contact pressure
  fires as soon as the dry pile settles (`FOAM FATAL`/NaN within ~ 0.1-0.3 s
  of the crashed v1 attempt).  With the closure but without the `pffDryMin`
  floor, the *deep* dry bed holds but the loose surface cells of the slope
  still avalanche and compact the column past `alphasMax` (v2, crash at
  ~ 0.19 s); the floor restores the angle of repose (v3).  The quantitative
  off/on census comparison belongs to the submerged
  [`pistonBeachBreaking`](../pistonBeachBreaking/) pair; this case demonstrates
  the emerged (run-up) extension with the closure on.

Status: **manual, deliberately not in the CI** (`build.yml` only lists
`laminar/pistonBeach`).  Experimental variant of `pistonBeachBreaking` with an
emerged (run-up) beach, for the next step of the airborne-sediment validation.
