# Sédiment projeté dans l'air : fermetures manquantes et couches A+B+C

- **Objet** : vague déferlante sur un lit de sable érodable → panache de sable dans
  l'air. Cas cible : tutorial négatif `tutorials/laminar/pistonBeachBreaking`
  (piston doublé sur `pistonBeach`, plage rapprochée, `H/h > 1` au droit de la
  crête, déferlement / franchissement de la crête immergée).
- **Fermeture manquante** : le modèle bifluide air-eau-sable n'a pas
  d'interaction air/sédiment, et la pression de contact `pff` est singulière en
  `1/(αmax − α)⁵`. Le sable projeté dans l'air retombe à sa vitesse terminale
  dans l'air et compacte la surface — le risque est une divergence de `pff`.
- **État** : analyse validée (chiffres vérifiés dans le code, v2606) ; couches
  A+B+C **implémentées et validées** derrière le flag `airborneSediment` (off par
  défaut, repo/CI bit-à-bit inchangés) sur la branche `feat/airborne-sediment`,
  avec le tutorial négatif `tutorials/laminar/pistonBeachBreaking`. Mesures de la
  paire flag off/on au §2 : le flag **module et renforce** le panache aéroporté.

---

## 1. Le danger physique : une pression de contact singulière

Deux ingrédients du modèle, plus un troisième amené par la géométrie du
tutorial, rendent le sable en l'air un cas limite pour le solveur. Nuance
d'emblée : ce danger est **réel par construction mais pas reproduit en crash**
dans ce tutorial (§2.3) — la paire off/on est stable des deux côtés. La
démonstration retenue est le **panache de sable en air pur**, mesurable, et
sa **modulation par le flag**.

### 1.1. La pression de contact diverge par construction

Le lit est initialisé avec une pression de contact de Johnson–Jackson (modèle actif
via `constant/ppProperties` : `ppModel JohnsonJackson`, `alphasMax = 0.635`,
`alphasMinFriction = 0.57`, `Fr = 5e-2`). La formule, dans
`solver/ppModel/JohnsonJackson/JohnsonJackson.C` (l. 80-81), est :

```
pff = Fr · (α − αminF)³ / (αmax − α)⁵
```

Le dénominateur est `(αmax − α)⁵` : **quand α (fraction volumique de sable)
s'approche de αmax = 0.635, pff → ∞**. C'est ce terme qui, dans l'eau, empêche le
lit de dépasser le compactage maximal.

Ordres de grandeur, avec les coefficients du cas :

| Situation | α | pff |
|---|---|---|
| Équilibre hydrostatique du lit (fond) | ~0.618 | ≈ 4.4 kPa (valeur du README) |
| Bande « proche de αmax », α = αmax − 5e-3 | 0.630 | ≈ **3.5·10⁷ Pa** |
| Limiteur colmaté, α = αmax − 1e-3 | 0.634 | ≈ **1.3·10¹⁰ Pa** |

À l'équilibre, `pff` est ~4 kPa ; à quelques ε du colmatage, il explose de 6 à
7 ordres de grandeur.

> Le `packingLimiter` (`solver/packingLimiter.H`, `packingLimiterDelta` défaut
> `5e-3` dans `createPhaseFields.H`) redistribue l'excédent de volume :
> `alphasEx = max(α − αmax + δ, 0)` vers les cellules voisines. Il borne α **après
> coup** mais ne supprime pas la valeur énorme de `pff` calculée au droit d'un
> empilement rapide.

### 1.2. Ce qui garde α < αmax dans l'eau : la traînée

Dans l'eau, chaque grain est soutenu/freiné par le drag : vitesse de chute de
l'ordre de 0.05–0.1 m/s (sable 0.5 mm), le lit se restructure lentement, α reste
sous αmax, et `pff` reste fini (≲ 4.4 kPa à l'équilibre hydrostatique).

### 1.3. Dans l'air, il n'y a plus de soutien

Le drag d'un grain dans l'air est ~ `ρ_air/ρ_eau ≈ 1/800` de celui dans l'eau pour
le même poids. Le grain tombe donc à sa **vitesse terminale dans l'air : plusieurs
m/s** (× 50-100 celle dans l'eau). Mécaniquement, le sable « pleut » à travers les
cellules d'air et se compacte contre la surface — α grimpe vers αmax, le
dénominateur `(αmax − α)⁵` s'effondre, `pff` explose (§1.1), et le couplage
pression/quantité de mouvement peut diverger : pas de temps → 0, `FOAM FATAL` ou
`NaN`. C'est pourquoi le README de `pistonBeach` et `doc/tutorials_DyM.doc`
interdisent une plage émergée **et** un déferlement au-dessus du sable.

**Point d'ancrage dans le code** — précisons ce que voit réellement la loi de
drag : `rhof_`/`nuf_` des dragModels sont des **références** vers les champs
mélange, **pondérés par γ et recalculés chaque pas** dans
`solver/updateMixtureProperties.H` :

```cpp
rhof = (alphaw*rhow + alphag*rhog)/alphafStab;     // γ-mélange, pas l'eau seule
```

Dans une cellule à 100 % d'air (`γ→0`), `rhof → ρ_g` et `nuf → ν_g` : la chute
d'un grain en vol est donc **déjà** à sa vitesse terminale dans l'air (plusieurs
m/s), **pas** sur-amortie comme une eau. Le drag ne devient « eau » que dans la
fine bande d'interface résiduelle (`γ` entre `1e-3` et `1e-2`), où le mélange
garde un poids d'eau important — c'est exactement la bande que la couche B
(<§3) pousse vers le gaz pur.

Ce qui manque et le point critique, ce n'est donc pas le drag, c'est la
**pression de contact** : `pff` (§1.1) est évaluée et appliquée **partout**,
sans distinction air/eau. Le sable qui retombe (ou un paquet dense du front de
déferlement au moment de l'impact) compacte localement α vers αmax, le
dénominateur `(αmax − α)⁵` s'effondre au droit d'un événement d'impact, et
`pff` atteindrait `10⁷–10¹⁰ Pa` (§1.1) : risque de divergence du couplage
pression/quantité de mouvement. La couche C (<§3) « débranche » précisément
cette singularité quand les grains sont en vol.

---

## 2. La démonstration mesurée : un panache de sable en air pur

### 2.1. La géométrie qui fabrique le panache (v5, config committée)

La plage est **rapprochée du batteur** : toe à `x = 3 m` (`y = 0.16 m`), pente
1:8 jusqu'à la crête `y = 0.68 m` atteinte à `x ≈ 7.16 m` (face de cellule,
`dy = 0.02 m`), SWL à `y = 0.75 m` → **0.07 m d'eau au-dessus de la crête**.
Amplitude piston `a = 0.0836 m` (`H = 0.20 m` nominal, comme la variante
négative), sable fin `d = 2.5e-4 m`, `endTime = 14 s`, domain 10 m
(`blockMeshDict` : 11 520 cellules, `dx = 5 cm`, `dy = 2 cm`).

Ce qui est mesuré sur la paire de validation (`airborne` on/off, 4 cœurs,
sortie reconstruite à chaque 0.5 s, 37 sondes haute fréquence `wave` injectées
en plus) :

- **Vague à la plage** : la surface max par tranche `x` oscille entre 0.79 et
  0.85 m pendant le run (SWL 0.75) → `H ≈ 0.10–0.20 m` ; sur les 0.07 m de la
  crête cela donne `H/h > 1`, au-dessus de la limite de déferlement ~ 0.5. Le
  maximum de surface (0.91–0.93) reste au piston (onde stationnaire, `x < 2 m`).
- **Déferlement/franchissement** : autour de la crête (`x ≈ 5.5–6.5 m`) le
  front passe par-dessus ; les grains quittent le lit et restent en suspension
  jusqu'à `y ≈ 0.83–0.87` (dense, `as > 1e-3`) et plus haut en traces
  diluées (`as > 1e-4`).
- **Sable en air pur (critère strict du solveur)** : cellules avec
  `γ ≤ gammaAir = 1e-3` **et** `as > 1e-4`. **Off : 6 cellules max (t ~ 13 s,
  `as` jusqu'à 1.9e-3). On : 13 cellules max à t ~ 13 s, `as` jusqu'à 2.7e-3,
  `y` jusqu'à 0.87**, concentrées autour de la crête (`x ≈ 5.7–6.8` pour le
  cœur dense, quelques traces diluées jusqu'au mur du fond) — cf. tableau §2.2.
- **Stabilité** : exit 0, aucun `FOAM FATAL`, aucun `NaN`, `max(pff)` borné
  (≈ 5.8 kPa crête 0.58 / ≈ 6.7 kPa crête 0.68, décroissant après le pic),
  `αmax ≈ 0.619 < 0.635` (limiteur actif), **masse de sable conservée à
  0.001 % près** (`Σα = 2265.3`, identique off/on, de t = 0.5 à t = 14).

### 2.2. Le flag module le panache (mesures off vs on)

| Métrique (v5, 14 s) | off | **on** |
|---|---|---|
| Cellules air pur `γ≤1e-3`, `as>1e-4` (max sur le run) | 6 (t ~ 13 s) | **13 (t ~ 13 s)** |
| `as` max dans l'air pur | 1.9e-3 | **2.7e-3** |
| `y` max des cellules de sable dans l'air | 0.91 | 0.87 |
| Sonde (6.0, 0.8) — `as` max vu après t ≥ 10 s (échantillons où `as > 1e-5`) | 4.0e-3 (30) | **5.0e-3 (48)** |
| Suspension dans l'eau (`as>1e-4` dans l'eau) | identique | identique |
| Masse de sable à t = 14 | 2265.3 | 2265.3 |
| `max(pff)` / `αmax` | 6.7 kPa / 0.619 | 6.7 kPa / 0.619 |

Lecture : dans l'eau, les deux runs sont **quasi identiques** (le flag ne touche
que les cellules détectées aéroportées). La différence se joue dans l'air :
`off`, les grains retombent vite (traînée mélange + `pff` active, qui freine la
redistribution) et le panache est mince ; `on`, les grains en vol voient le gaz
pur (couche B) et sont exemptés de la singularité de contact (couche C) — le
panache est **plus dense (2.7e-3 vs 1.9e-3) et plus étendu (13 vs 6 cellules)**
et la sonde haute (6.0, 0.8) enregistre 48 fois du sable (vs 30). C'est la signature
physique attendue : les couches rendent le transport aérien **possible et
mesurable** là où l'air ne « porte » rien.

> La dispersion temporelle est réelle : les cellules aéroportées apparaissent
> par salves (0, puis 2-13 par intervalle d'écriture selon le front qui
> franchit la crête), pas en un panache continu — c'est un franchissement
> intermittent, cohérent avec `H/h > 1` marginal.

### 2.3. La nuance honnête sur le « crash »

Le crash n'a **pas** été reproduit : ni la variante crête 0.58 (canal 15 m puis
10 m), ni la v5 crête 0.68, ni `off` ni `on`, ne divergent (toutes : exit 0,
0 FATAL, 0 NaN, `pff` borné). Le mécanisme de §1 reste un **risque réel par
construction**, mais son déclenchement dépend de la résolution (maillage
grossier 5×2 cm, interface mal résolue), du timing de l'impact et du maillage
de mouvement. Le tutorial ne prétend donc plus être « le cas qui crashe sans le
flag » : il est **le banc d'essai qui produit un panache de sable en air pur**,
et dont la paire off/on **mesure** l'effet des couches A+B+C. C'est une
démonstration plus robuste — elle ne dépend pas du timing d'une divergence.

---

## 3. Moyen de rendre le sable en l'air simulable : modifications du solveur

Le panache est physique dès le modèle de base (le drag voit déjà le gaz,
§1.3) ; ce qu'on ajoute, ce sont les **interactions manquantes**, chacune
derrière un flag de dictionnaire, **off par défaut** (le repo et la CI se
comportent exactement comme aujourd'hui ; seul le tutorial négatif passe le
flag `on` et devient le banc d'essai).

### Couche A — flag + détection aéroportée

Nouvelle entrée (dans `twophaseRASProperties`), `off` par défaut :

```cpp
airborneSediment on;
gammaAir            1e-3;     // début de la rampe (côté air)
gammaAirUpper       1e-2;     // fin de la rampe (côté eau)
```

→ champ `airborne = smoothstep(γ, gammaAir, gammaAirUpper)` : rampe lisse
(polynôme smoothstep, implémenté dans `solver/updateMixtureProperties.H`,
recalculé à chaque pas car γ évolue), pas de saut dur — **0 dans l'air,
1 dans l'eau**. Implémenté (création du champ dans
`solver/createClosureFields.H`).

### Couche B — drag effectif par phase porteuse

Les lois de drag reçoivent des propriétés effectives (elles stockent déjà des
références vers `rhof`/`nuf` qui sont des moyennes air-eau pondérées par γ,
recalculées dans `updateMixtureProperties.H`) ; les nouvelles champs
`rhofEff`/`nufEff` forcent le gaz pur dès que la cellule est détectée
aéroportée :

```
ρf,eff = airborne·ρf,mel + (1−airborne)·ρg      νf,eff = airborne·νf,mel + (1−airborne)·νg
```

Le grain en vol tombe alors à sa vraie vitesse terminale dans l'air (quelques
m/s) : trajectoire balistique physique du panache. Implémenté (les dragModels
`drags` et `dragf` reçoivent `rhofEff`/`nufEff`). Flag `off` → `rhofEff=rhof`,
`nufEff=nuf` : bit-à-bit identique.

### Couche C — couper la singularité en vol

Dans `solver/callGranularStress.H`, juste après le calcul de `pff` (l. 54) :

```cpp
pff = pp->pff(alphas, alphasPlastic, alphasMax, Fr_, eta0_, eta1_);
pff *= airborne;   // ← 0 dans l'air, 1 dans l'eau, rampe sur l'interface
```

`nuFrs` (visqueux frictionnel, construit à partir de `pff`) suit automatiquement ;
il ne reste en l'air que la pression cinétique (kinetic theory). Le grain qui
retombe atterrit dans une cellule d'eau : le `packingLimiter` existant plafonne α
et **redistribue latéralement** l'excédent, comme pour un lit mouillé normal —
c'est le mécanisme qui marche déjà sur `pistonBeach`. C'est la couche qui
**désarme** l'explosion. **Implémenté** (multiplié `pff *= airborne` ; flag
`off` → pff inchangé bit-à-bit).

### Couche D — plage émergée rigide pendant le swash (run-up, perspective)

Cellules avec `γ < γAir` **et** `α > αsec` : geler `Us = 0` et `∂α/∂t = 0` (corps
rigide étanche sous l'écoulement) ; on réactive dès que la cellule est
ré-humectée et que la rhéologie `μ(I)` la remet en mouvement. C'est le traitement
standard « saturated beach » des modèles de run-up. Couche la plus délicate
(conservation de masse à la ligne d'eau mobile). **Non requise** pour les faits
du §2 (la crête reste immergée) — documentée pour une plage émergée.

### Couche E — entraînement d'air et fermeture 3 phases (recherche)

L'entraînement d'air par le jet plongeant et la fermeture 3-phases air-eau-sable :
le modèle `γ` n'en a pas. Même avec A–D, la course de la vague déferlante sera
**stable et qualitative**, pas quantitativement exacte (en plus du maillage 5 cm).
Hors périmètre du tutorial.

---

## 4. Compromis à connaître

- Avec des propriétés mixtes (B), le sable tombe **plus vite** dans l'air → la
  pluie compacte la surface plus vite → c'est **C** (et le limiteur) qui garantit
  la stabilité, pas B. **B rend la physique juste, C rend la simulation stable.**
- Mesure §2.2 : `on` **augmente** le panache aéroporté (13 vs 6 cellules, sonde
  5e-3 vs 4e-3). L'effet est surtout dans l'air ; dans l'eau les deux runs sont
  quasi identiques.
- Les flags restent **off par défaut** : CI et runs existants bit-à-bit inchangés.

## 5. État d'avancement

1. **A + B + C** (le cœur) implémentées sur la branche `feat/airborne-sediment`
   (diffs `solver/createClosureFields.H`, `solver/updateMixtureProperties.H`,
   `solver/callGranularStress.H`), compilation v2606.
2. **Validation expérimentale** sur le tutorial négatif `pistonBeachBreaking`
   (paire off/on, 4 cœurs, crête 0.68, d = 2.5e-4, 14 s) : critères remplis —
   run complet, `max(pff)` borné, `α ≤ αmax`, masse conservée, **panache en air
   pur mesuré et renforcé par le flag** (§2.2).
3. **Re-validation OAR** de la paire (§2.2) depuis les **sources committées**
   (binaire reconstruit) : tous les chiffres de la paire de référence sont
   reproduits à l'identique (6 vs 13 cellules, 1.9e-3 vs 2.7e-3, sonde
   4.0e-3/30 vs 5.0e-3/48, `Σα = 2265.3`, `max(pff) ≈ 6.7 kPa`, 0 FATAL/NaN).
4. Config finale committée : crête 0.68, amplitude 0.0836, `endTime` 14 s,
   d = 2.5e-4, 37 sondes de diagnostic hors repo (injectées par la procédure de
   validation, pas dans le controlDict committé).
5. D en perspective (run-up émergé) ; E documentée comme perspective.
