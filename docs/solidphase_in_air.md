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
- **Mise à jour (Lot I du `CHANGELOG.md`)** : ce panache était produit par un
  terme manquant dans l'équation du solide à l'interface eau/air. Une fois le
  terme ajouté, `pistonBeachBreaking` n'envoie plus de sable dans l'air (§2.2) :
  les couches A, B et C ne sont donc plus mises à l'épreuve par ce cas.
- **Mise à jour (Lot J du `CHANGELOG.md`)** : la plage émergée se perdait sous la
  houle à cause des mailles sans sable, dont la vitesse solide, sans
  signification, était convectée dans la surface du lit. Avec `alphaConvection`
  et `alphasEmpty`, `pistonBeachRunup` tient 10 s de houle sans les couches D, E
  et F. `alphaConvection` est incompatible avec la couche E (`bedLock`).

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

> **À relire après le correctif des flux absolus (voir `CHANGELOG.md`).** Les
> chiffres ci-dessus ont été obtenus avec un solveur qui créait de l'eau près du
> batteur : +3.6 % sur les 14 s, soit un niveau moyen remonté de 1.7 cm
> pour 7 cm d'eau sur la crête. Même paire, même critère, volume d'eau constant
> à 0.05 % près :
>
> | Métrique (14 s, flux absolus) | off | on |
> |---|---|---|
> | Cellules air pur `γ≤1e-3`, `as>1e-4` (max sur le run) | 3 | 3 |
> | Cumul sur les 28 écritures | 16 | 14 |
> | `as` max dans l'air pur | 1.5e-3 | **3.0e-3** |
> | `y` max des cellules de sable dans l'air | 0.85 | 0.85 |
> | Masse de sable à t = 14 | 2265.3 | 2265.3 |
> | `max(pff)` / `αmax` | 6.7 kPa / 0.619 | 6.7 kPa / 0.619 |
>
> Le panache est plus petit, et **le flag n'augmente plus son étendue** ; seule
> la concentration maximale double. Avec 3 cellules au plus et une écriture
> toutes les 0.5 s, l'échantillon est trop pauvre pour conclure sur l'effet du
> flag : il faudrait une vague plus haute ou un maillage plus fin.

> **Le panache lui-même était un artefact du solveur.** Dans l'équation du
> solide, il manquait le terme `-ghf·∇ρf` à l'interface eau/air
> (`solver/pU/pEqn.H`, présent dans celle du fluide) : le saut de `p_rgh` n'y
> était pas compensé et poussait les grains en suspension hors de l'eau. Même
> critère, 28 écritures sur 14 s :
>
> | Solveur, `nuMax`, flag | max de cellules | cumul |
> |---|---|---|
> | sans le terme, 1 m²/s, on | 3 | 14 |
> | sans le terme, 100 m²/s, on | 9 | 55 |
> | avec le terme, 1 m²/s, on | **0** | **0** |
> | avec le terme, 100 m²/s, on (tutoriel) | **0** | **0** |
> | avec le terme, 100 m²/s, off | **0** | **0** |
>
> Les conclusions tirées ci-dessus de la paire off/on ne tiennent donc plus.
> Sur la plage émergée (`pistonBeachRunup`), le sable en vol tombe de 45
> cellules au plus à 2 (5 avec un maillage deux fois plus fin).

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

### Couche C — couper la singularité en vol, garder le lit sec dense

Dans `solver/callGranularStress.H`, juste après le calcul de `pff` (l. 54) :

```cpp
pff = pp->pff(alphas, alphasPlastic, alphasMax, Fr_, eta0_, eta1_);
// ← 0 pour les grains dilués en vol, 1 pour le lit (eau ou sec dense),
//    rampe sur l'interface
pff *= max(airborne, pos(alphas - alphasMinFriction));
```

La **première version committée** (`pff *= airborne`, masque par γ seul) était
suffisante pour la crête immergée du §2 mais **incapable de tenir une plage
émergée** à l'arrêt : en masquant aussi le lit sec dense, le talus s'est trouvé
sans aucun support et s'est effondré en chute libre (`Us,y ≈ −g·t` mesuré dès le
premier pas), tandis qu'en flag `off` la pile sous-saturée recompattait vers
`αmax` et déclenchait la singularité (crash ~ 0.1–0.3 s du cas `pistonBeachRunup`
v1, `pff = 1.37e10 Pa` = plancher `max(αmax−α, 1e-3)⁵` de Johnson-Jackson).
Le masque retenu exempte de la pression de contact **uniquement les grains
dilués en vol** (α < `alphasMinFriction` = 0.57, le seuil d'activation de la
friction) : les paquets denses du jet restent pris en charge par le lit ou le
contact granulaire, et le panache réel (α ≪ 0.57) conserve la coupe. `nuFrs`
(visqueux frictionnel, construit à partir de `pff`) suit automatiquement.
La plage émergée du tutorial run-up est par ailleurs **initialisée à son
équilibre hydrostatique sec/mouillé** (`0_org/alpha.solid` : poids `(ρS−ρW)g h`
sous le niveau d'eau, `ρS g h` au-dessus), sinon même un lit dense supporté
recompatte et explose. **Implémenté** ; flag `off` → `airborne = 1` partout →
`pff` inchangé bit-à-bit.

Le masque suffit pour le **lit profond** (cellules à l'équilibre hydrostatique,
`pff` = surcharge, ~ 11 kPa au fond), mais il ne peut pas tenir la **surface**
de la plage : au sommet d'une colonne la surcharge est ~ 0, et la fermeture
Johnson-Jackson ne donne que `pff_JJ` ~ 25-90 Pa pour `α` ~ 0.600-0.605 —
**moins que le poids propre d'une cellule** (`~ rhoS·g·α·dy ~ 320 Pa`). Chaque
cellule de surface est donc sous-supportée dès le pas zéro ; la première à
lâcher est celle du **ligne de rivage** (là où la pente du lit croise le niveau
d'eau). Diagnostic fin précis (échantillonnage 5 ms, `diag_v6`) : cellule
(x ≈ 7.7-7.8, y ≈ 0.73-0.75, γ ≈ 0.5), `α` : 0.6004 → 0.54 (t = 0.04 s) →
0.45 (t = 0.09 s), passage sous `alphasMinFriction` = 0.57 dès ~ 0.03-0.04 s
→ `pff` → 0 sur toute la couche de surface, rampage du talus (‹Us› jusqu'à
-7 mm/s) et compaction de la colonne émergée au-delà de `αmax` → singularité
`pff ~ 1.37e10 Pa` (FPE à t ≈ 0.43 s au pas fin, x = 9.93, massivement
émergé ; évacuation de masse par l'outlet à t ≈ 0.18 s au pas grossier —
même germe, deux branches selon la séquence de pas : la défaillance est
**marginale**, non un défaut d'algorithmique).

Le correctif retenu agit sur l'**initialisation** (option 2 corrigée,
`0_org/alpha.solid` du cas run-up) : plancher `α ≥ 0.61` — au-dessus du seuil
de friction 0.57, `pff_JJ(0.61) ≈ 330 Pa ≈ le poids d'une cellule` — sur
**toutes** les cellules de lit. La première version du clamp (densifiée
seulement au-dessus du niveau d'eau, `y > 0.75`) ratait précisément les
cellules du ligne de rivage et les cellules sommitaux submergés où la
déstabilisation démarre ; le clamp complet les couvre (les cellules profondes,
déjà ≥ 0.61 par l'équilibre hydrostatique, sont inchangées par le `max()`).
Aucune recompilation (init `codeStream`).

Le **plancher `pffDryMin` (v3)** reste dans le solveur comme robinet gated
(`(1 - airborne)*pos(alphas - alphasMinFriction)` → terme exactement nul flag
off, bit-identique), mais il a prouvé sa faiblesse structurelle sur ce cas :
`max(pff, const)` n'ajoute aucun **gradient** de `pff`, or
`-grad(pff)/(α + αsmall)` est le seul terme qui s'oppose à la gravité sur la
pente (`solver/pU/UEqns.H`) — une valeur uniforme ne peut pas arrêter
l'avalanche ni la compaction (crash v3 à t ≈ 0.165 s, `pff` = 1.37e10 Pa). Le
cas run-up se valide avec `pffDryMin 0` et le clamp d'init.

> **À lire avant les couches D, E et F : les deux causes de l'effondrement.**
> Le diagnostic donné plus bas (« J-J n'a pas de branche de friction statique »)
> est incomplet. Le frottement de Coulomb est dans la rhéologie granulaire
> (`muss = 0.32`, pour une pente de 0.125) ; il était neutralisé par deux
> défauts, trouvés après ces couches :
>
> 1. **`nuMax = 1 m²/s`** (`constant/transportProperties`) plafonnait la
>    viscosité frictionnelle 100 à 1000 fois sous sa valeur au repos,
>    `muss·pff/(ρs·Dsmall)`. Le lit était un fluide de 2650 Pa·s, qui coule sur
>    la pente 1:8 à la vitesse du *creep* mesuré ci-dessous (3-30 mm/s). Les
>    tutoriels à plage utilisent maintenant `nuMax 1e2`.
> 2. **Le terme `-ghf·∇ρf` manquait dans l'équation du solide**
>    (`solver/pU/pEqn.H`). Au repos, `p_rgh` tombait à 2000-6000 Pa sous la
>    plage au lieu de 7357 Pa, ce qui soulevait le sable à la ligne d'eau et
>    aspirait l'eau vers la plage.
>
> Plage émergée au repos (piston arrêté, 5 s), avec les couches D + E + F :
> variation du lit de -8.0 cm avant, -1.3/+0.7 cm avec les deux corrections
> (`nuMax 1e4`), -1.8/+0.5 cm avec `nuMax 1e2`. Sans ces couches, la plage
> tient aussi au repos avec `nuMax 1e2` (-1.9/+1.6 cm), mais pas sous la houle :
> le sable sec proche du mur de droite se compacte jusqu'à `αmax`.

### Couche E — gel cinématique du lit sec émergé (bedLock, ex-« perspective D »)

Cellules avec `γ < γAir` (émergées) **et** `α > alphasMinFriction` (denses) :
geler `Us = 0` (après la correction de pression, `pU/pEqn.H`) et
`∂α/∂t = 0` (`alphaEqn.H`), tant que `mag(Us) < bedLockUsMag` — un corps rigide
au repos. Le masque se réarme à chaque solve d'α et relâche dès que la cellule
est ré-humectée (`airborne → 1`) ou que la rhéologie la remet en mouvement
(`|Us| ≥ bedLockUsMag` — threshold fluxible, valeur retenue **0.1 m/s**, voir
plus bas ; le défaut du code reste `1e-4 m/s`) :
c'est le traitement standard « saturated beach » des modèles de run-up.
Gated par le switch `bedLock` (off par défaut) **et** par `(1 − airborne)`
(exactement zéro quand `airborneSediment` est off : refs/CI bit-identiques).

> **Pourquoi 0.1 m/s et pas 1e-4 (le défaut naïf).** Mesuré sur le cas : la pente
> sèche 1:8 *creep* immédiatement sous la contrainte tangentielle (le J-J n'a
> pas de branche de friction statique), les cellules du coin aval courent à
> **3-30 mm/s dès t = 0.08 s**. Avec `bedLockUsMag 1e-4 m/s` (0.1 mm/s) le
> masque ne s'arme **jamais** (pos(seuil−|Us|) = 0 partout), l'α est advectée au
> lieu d'être figée, et le coin (x = 9.97, y = 0.97) ratchette 0.616 → 0.635 =
> `αmax` en ~0.2 s → `pff` sature → FPE (diag L34, t = 0.2057 s, exit 136).
> À 0.1 m/s le gel couvre tout le creep mesuré (marge ≥ 3×) tout en restant
> ~2 ordres de grandeur sous la vitesse de la vague/swash (> 1 m/s) : le
> relâchement se produit bien à l'arrivée de la houle.

### Couche F — plancher hydrostatique résolu en profondeur (bedSupport)

Nouveau champ `bedSupportFloor` (gated par le switch `bedSupport`, off par
défaut) : à chaque appel de fermeture, sur chaque cellule packée
(`pos(alphas − alphasMinFriction)`), mouillée ou sèche,

```cpp
pff = max(pff, bedSupportFloor);
bedSupportFloor = aRef (rhoS − rhoW) g hWet + aRef rhoS g hDry
```

avec `hWet/hDry` la profondeur sous le lit respectivement sous / au-dessus du
niveau d'eau (`yBed(x) − y`, split au SWL) et les constantes **miroir exact de
l'init** de `0_org/alpha.solid` (même aRef = 0.60, ρs/ρw, g, géométrie 1:8).
C'est la cible de colonne statique que l'init bissectionnait, ré-armée à chaque
pas sur chaque cellule dense — y compris les **cellules profondes submergées
(`γ = 1`), que le masque de la couche E ne couvre jamais** et dont le déficit
hydrostatique d'init (~ 7 %) drainait la colonne vers `αmax` (le crash 0.18 s
de toutes les pièces sèches seules). Les surcharges transitoires de la vague
passent au-dessus du plancher : la dynamique J-J répond normalement. Structurée
comme toute pression scalaire, elle ne peut **pas** tenir la composante
tangentielle de la gravité sur la pente émergée — c'est le rôle de la couche E.
F est exactement zéro quand le switch est off → refs/CI bit-identiques.

### Couche G — entraînement d'air et fermeture 3 phases (recherche)

L'entraînement d'air par le jet plongeant et la fermeture 3-phases air-eau-sable :
le modèle `γ` n'en a pas. Même avec A–F, la course de la vague déferlante sera
**stable et qualitative**, pas quantitativement exacte (en plus du maillage 5 cm).
Mesuré sur `pistonBeachRunup` : au-delà de ~ 12 s de run-up, le limiteur VOF
géométrique casse **dans la zone du générateur (x < 3)** — FPE à 11.9514 s dans
la correction MULES de `γ`, `max(γ) = 1.19`, population `γ > 1` chronique
pré-existante du piston (le fixture immergé `rvo-off`, switches off, montre le
même `max(γ) = 1.197` dans la même zone et complète ses 14 s) : limite du modèle
d'interface mono-front dans le déferlement, **pas de la fermeture granulaire**
(détail §5.6). Hors périmètre du tutorial.

> **Cause trouvée depuis : ce n'était pas une limite du modèle d'interface.**
> L'équation de `γ` utilisait la divergence du flux relatif au maillage, qui
> crée de l'eau dans les cellules comprimées par le batteur. Avec les flux
> absolus (`CHANGELOG.md`), `max(γ)` reste à 1.000 et la FPE au générateur
> disparaît.

---

## 4. Compromis à connaître

- Avec des propriétés mixtes (B), le sable tombe **plus vite** dans l'air → la
  pluie compacte la surface plus vite → c'est **C** (et le limiteur) qui garantit
  la stabilité, pas B. **B rend la physique juste, C rend la simulation stable.**
- Mesure §2.2 (avant le correctif des flux absolus, voir la note de ce
  paragraphe) : `on` **augmente** le panache aéroporté (13 vs 6 cellules, sonde
  5e-3 vs 4e-3). L'effet est surtout dans l'air ; dans l'eau les deux runs sont
  quasi identiques. Ce panache était un artefact (même note) : l'effet du flag
  reste à mesurer sur un cas qui projette réellement du sable.
- Les flags restent **off par défaut** : CI et runs existants bit-à-bit inchangés.

## 5. État d'avancement

1. **A + B + C** (le cœur) implémentées sur la branche `feat/airborne-sediment`
   (diffs `solver/createClosureFields.H`, `solver/updateMixtureProperties.H`,
   `solver/callGranularStress.H`), compilation v2606. La couche C a été
   **affinée** après le crash v1 du cas run-up (plage émergée) : le masque
   `max(airborne, pos(alphas - alphasMinFriction))` coupe `pff` pour les grains
   dilués en vol mais le conserve pour le lit sec dense (sinon le talus s'effondre
   en chute libre), et l'init du cas run-up tient l'équilibre hydrostatique
   sec/mouillé. Après le crash v2 (0.19 s, éboulement de la **surface lâche**
   du talus — cellule juste au-dessus du seuil de friction, `pff` ~ 0), la
   couche C a reçu en 2e raffinement le **plancher de friction statique**
   `pffDryMin` (v3, géré par le cas, défaut 0 ; gated par `(1 - airborne)` →
   flag `off` bit-identique), qui rend à la pente émergée son angle de repos.
2. **Validation expérimentale** sur le tutorial négatif `pistonBeachBreaking`
   (paire off/on, 4 cœurs, crête 0.68, d = 2.5e-4, 14 s) : critères remplis —
   run complet, `max(pff)` borné, `α ≤ αmax`, masse conservée, **panache en air
   pur mesuré et renforcé par le flag** (§2.2).
3. **Re-validation OAR** de la paire (§2.2) : tous les chiffres de la paire de
   référence sont reproduits à l'identique (6 vs 13 cellules, 1.9e-3 vs 2.7e-3,
   sonde 4.0e-3/30 vs 5.0e-3/48, `Σα = 2265.3`, `max(pff) ≈ 6.7 kPa`, 0
   FATAL/NaN) — avec le binaire v2 (raffinement du masque, job `rv_pbb_runup_v2.794156`).
   Rejoué en clôture avec le binaire L3+L4 (plancher + gel, §5.6) : chiffres
   inchangés — le plancher est **nul dans l'eau** (`airborne = 1`) et le masque
   l'est aussi (`(1 − airborne) = 0`), la paire immergée ne bouge pas.
4. Config finale committée : crête 0.68, amplitude 0.0836, `endTime` 14 s,
   d = 2.5e-4, 37 sondes de diagnostic hors repo (injectées par la procédure de
   validation, pas dans le controlDict committé).
5. **Campagne plage émergée `pistonBeachRunup` — le crash `~ 0.18 s` est un
   e-folding de creep, pas la vague.** Toutes les pièces sèches seules meurent
   au même délai constant (~ 0.165-0.19 s) quel que soit le site dominant :
   la contrainte tangentielle `g·sinθ ≈ 1.22 m/s²` de la pente 1:8 n'est
   compensée par **aucune pression scalaire** (J-J sans branche de friction
   statique) → le lit creep dès t = 0 et le point de compaction `αmax` (le
   plus vulnérable) lâche en ~ 0.18 s (v3 0.165, v7 0.181, v8 ~ 0.18,
   L3 0.180, L4 ~ 0.18, L34 0.206). Le front de vague est encore à x ≈ 0.5 m
   à t = 0.18 s (période 1.5 s, célérité ~ 2.5 m/s) : la vague n'y est pour
   rien. Chaque fermeture scalaire seule règle **une** composante et laisse
   l'autre tomber : gel sec seul → compaction du culot **submergé**
   (9.88, 0.01, γ = 1) ; plancher seul → flush de la pente sèche émergée
   (masse α 1.29 → 0.04) ; clamp d'init seul → surface de la ligne de rivage.
6. **La solution retenue (validation complète) : couches E + F ensemble, sans
   recouvrement.** E (gel) supprime le DOF de cisaillement de la pente
   **émergée sèche** (`(1−airborne)`, jamais le submergé) ; F (plancher
   hydrostatique) tient la compression de la colonne **submergée** près de
   `αmax`. Seul paramètre ajusté vs le défaut du code : `bedLockUsMag 0.1`
   (le creep mesuré 3-30 mm/s rendait le défaut 1e-4 muet, diag L34 →
   FPE 0.2057 s). Banc de stress (diag_L34u, 0.6 s, écriture 0.02 s,
   `pffDryMin 0` pour isoler la paire) : 0.6 s exit 0, `max(α) = 0.6209`
   constant (≪ 0.635, aucune compaction), masse 1.2920 → 1.2900 (−0.16 %),
   `max|Us|` du lit 0.2-0.7 m/s (aucun flush). Validation complète
   (`rv_pbb_runup_L34_full`, OAR 794287 puis 794299 recadré) :
   - runup **on** : clean jusqu'à **11.5 s** — ~8 périodes de houle, run-up et swash continus
     depuis l'arrivée vers t ≈ 4-5 s — le lit tenu à chaque critère (`max(α) = 0.6209` constant, masse −0.2 %
     à 11.5 s, zéro `γ > 1` sur la plage, `max(pff)` échantillonné 1.65e5 Pa ≪ saturation) ;
   - runup **off** : ressort le crash 0.18 s attendu (plage sèche ill-posée,
     capturé, n'arrête pas le job) ;
   - paire rvo immergée (14 s) : chiffres §2.2 reproduits à l'identique
     (6 vs 13 cellules air-pur, sonde 4.0e-3 vs 5.0e-3, `Σα` et `pff` identiques)
     — les fermetures ne touchent pas le fixture immergé (bit-identique).
   Limite connue, documentée (couche G) : au-delà de ~ 12 s le runup bute sur
   le **limiteur VOF géométrique dans la zone du générateur (x < 3)** — FPE à
   11.9514 s dans la correction MULES de `γ`, `max(γ) = 1.19`, population
   `γ > 1` chronique pré-existante du piston (le fixture immergé rvo-off,
   switches off, montre le même `max(γ) = 1.197` et complète ses 14 s) :
   limite du modèle d'interface mono-front dans le déferlement, pas de la
   fermeture granulaire. *(Résolu depuis par les flux absolus : voir la note de
   la couche G.)* Les deux switches restent off par défaut → refs/CI
   bit-identiques.
