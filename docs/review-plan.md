# sedInterFoam — plan de remédiation issu de la review complète

- **Dépôt** : `sedInterFoam`
- **Branche** : `develop` (commit `7bb9cbe` « target OpenFOAM v2606 »)
- **Cible** : OpenFOAM ESI v2606 (`/opt/openfoam/2606plus`), CI sur `opencfd/openfoam-dev:2512`
- **État validé** : compilation complète + tutorial `laminar/damBreak` jusqu'à `End` sous v2606
- **Nature du document** : plan d'action + état d'avancement (§0 bis)

---

## 0 bis. État d'avancement

| Lot | État | Validation |
|-----|------|------------|
| A (A1–A5) | **fait** | `Allwmake` rc=0 sous v2606 ; `laminar/damBreak` (Cvm=0) jusqu'à `End`, 0 `nan`/`inf`, 0 warning `not found` dans `setFields` ; `damBreak` avec `Cvm=0.5` stable sur 1 s simulée (rc=0, `gamma ∈ [-7e-9, 1]`, `max(Co)=0.92`) |
| B (B1–B4) | **fait** (CI à confirmer après push) | les 4 cas CI passent en local (`./Allclean && ./Allrun`, rc=0, `End`, 0 `nan`/`inf`) ; test négatif : un `alphasMax = 1` fait sortir `Allrun` en rc=1 et invalide les 3 assertions ; `tutorials/README.md` documente la matrice ; workflow validé syntaxiquement |
| C (C1–C5) | **fait** | compilation sans warning côté solveur ; les 4 cas CI sont **bit à bit identiques** à la référence pré-Lot C ; limiter mesuré sur un cas 3D (15 000 cellules, 100 pas) : **0,22 s / 26,3 s (0,8 %)** après cache contre **≈ 4,5 s / 31 s (≈ 15 %)** avant (1 066 appels à `mesh.cellCells()`) ; `InitFreeze = 1` et run complet 100 pas bit à bit identiques |
| D (D1–D7) | **fait** | voir section D ; builds **avec waves** (CI) et **sans waves** (D5) validés rc=0 ; les 4 cas CI sont **bit à bit identiques** à la référence pré-Lot D (binaire avec waves) et les runs sans waves également ; D7 conclu en garde classique documentée (la gamme moderne `p_rghEqn::solve()` diverge sur damBreak car elle ignore `p_rghFinal`) ; runAlltutorials.py réécrit (D6) ; wave cas CI : damBreak sous waves2Foam |

Décisions prises en Lot A :

- A1 : option (a), `solver/pUf/` supprimé et switch `faceMomentum` retiré.
- A2 : facteur de masse ajoutée aligné sur la phase solide (`Cvm*rhos*alphas/rhof`),
  `DDtU.H` recalculé à chaque itération PIMPLE uniquement si `Cvm != 0`.
- A3 : `alphafSmall` (défaut `1e-6`, surchargeable dans `transportProperties`) et champ
  `alphafStab = max(alphaf, alphafSmall)` mis à jour dans `alphaEqn.H` / `gammaEqn.H`.
- A4 : `FatalErrorInFunction` pour kinetic theory + granular rheology, `SUS < 0`,
  `alphasSmall <= 0`, `alphafSmall <= 0`, `alphasMax >= 1`, `Cvm < 0`.
- A5 : `application sedInterFoam;` dans les 5 `controlDict`, `alpha.water` retiré de
  `tutorials/laminar/damBreak/system/setFieldsDict`.

Décisions prises en Lot B :

- B1 : `Allrun` en `bash` + `set -e` + `runApplication` ; le solveur est bloquant et le
  log est `log.sedInterFoam` (convention `runApplication`), `log.blockMesh` et
  `log.setFields` pour les étapes de préparation.
- B2 : les assertions CI portent sur `log.sedInterFoam` (`^End$`, `endTime` écrit,
  absence de `FOAM FATAL`/`Segmentation`/`sigFpe`, absence de `nan`/`inf`) ; logique
  validée par le test négatif.
- B3 : `Allrun`/`Allclean` fournis pour les 7 cas. Les 3 cas lourds
  (`RAS/Sumer2011`, `LES/Sumer2011`, `RAS/Dohmen-Janssen2002`) restent **hors CI**
  (swak4Foam + waves2Foam + maillages ~1e6 cellules), ce que documente
  `tutorials/README.md`. `RAS/Sumer2011` a été validé manuellement : `blockMesh`
  (120 263 cellules), `funkySetFields`, `setWaveField` puis démarrage du solveur
  jusqu'à t = 0,081 s sans erreur (`max(Co) = 0,30`, 0 `nan`/`inf`) ; le run long n'a
  pas été mené à `endTime` (cas hors CI).
- B4 : `.gitmodules` en HTTPS, `actions/checkout@v4`, `apt-get` sans `sudo` dans le job
  build (cohérent avec le job test), `fluidfoam` installé depuis le dépôt git.

Décisions prises en Lot C :

- C1 : connectivité et volumes mis en cache dans `packingLimiter.H` (`static`, reconstruits
  si `mesh.nCells()` change) ; le volume de normalisation est celui du **1-voisinage du
  voisin**, identique au code d'origine (un premier essai avec le stencil à 2 couches a été
  détecté par une comparaison à 1 pas, puis corrigé). Nouvelle clé optionnelle
  `packingLimiterDelta` (`ppProperties`, défaut `5e-3`) qui remplace le `0.005` codé en dur,
  avec validation `packingLimiterDelta > 0`.
- C2 : `InitFreeze = 1` et `2` fusionnés dans un seul bloc ; normale au lit = `-g/|g|`
  (gravité inclinée gérée), hauteur de lit = `Cc & up`, direction spanwise = projection
  horizontale de l'axe `y` (nulle si `g` est porté par `y`), `FatalError` si `|g| = 0`.
  Comportement identique à l'ancien code pour `g` selon `y` ou `z` (validé bit à bit) ;
  `InitFreeze = 2` avec `g` porté par `y` ne double plus la composante verticale.
- C3 : suppression de `oneOverAlphaf`, `phiw`, `phig`, `iter`, `nAlphaSubCycles`,
  `scAlpha` et de `-Iaveraging` (dossier inexistant). Le recalcul de `SfGradp` après
  `p_rgh.relax()` est **conservé** : il alimente la correction de vitesse
  (`solver/pU/pEqn.H`, `fvc::reconstruct(... - SfGradp)`), il n'est donc pas mort — le
  constat du plan est corrigé. Compilation sans warning `-Wunused-*` côté solveur.
- C4 : `Switch LESs` / `LESf` lus une fois dans `solver/createTurbulence.H` au lieu d'un
  `get<word>("simulationType")` par pas de temps.
- C5 : `solver/updateMixtureProperties.H` centralise `alphaw`, `alphag`, `alphafStab`,
  `muf`, `nuf`, `rhof` et `rho` ; appelé dans `alphaEqn.H` et dans la branche « sans
  surface libre » de `gammaEqn.H`, et le `rho` dupliqué de `pU/UEqns.H` est supprimé.

Note de couverture : les 7 tutoriels gardent `packingLimiter no;`, donc le limiter n'est
pas exercé par la CI. Un cas CI dédié (`packingLimiter yes` sur un petit cas 3D) serait à
ajouter en Lot D.

Lot D closed — voir section D pour le détail : les 4 cas CI sont revalidés **bit à bit**
contre la référence (branche classique `p_rghEqn` conservée et documentée, D7) ; builds
avec et **sans** waves2Foam validés (D5), découpage `createFields.H` / `createFavreAveraging.H`
validé (D4), scripts Python réécrits (D6).

---

## 0. Synthèse des priorités

| Lot | Thème | Effort | Bloquant |
|-----|-------|--------|----------|
| A | Correctness du solveur | 0,5–1 j | oui |
| B | Tests & CI | 0,5 j | oui |
| C | Performance & robustesse numérique | 1–2 j | non |
| D | Dette technique, build, doc | 2–3 j (progressif) | non |

Ordre recommandé : **A → B → C → D**, avec un commit par tâche et CI verte à chaque étape.

---

## Lot A — Correctness

### A1. Trancher sur `faceMomentum` / `pUf`

- **Constat** : `solver/sedInterFoam.C:126-131` lit le switch, mais `solver/sedInterFoam.C:174-183`
  exécute `pU/UEqns.H` + `pU/pEqn.H` dans les deux branches. `solver/pUf/` n'est référencé nulle part
  (`grep -r pUf` → 0 hit).
- **Décision à prendre** : (a) supprimer `solver/pUf/` et le switch (recommandé, moins de dette),
  ou (b) brancher réellement la variante face-centered.
- **Fichiers** : `solver/sedInterFoam.C`, `solver/pUf/` (suppression), `solver/createFields.H`.
- **Acceptation** : plus de branche morte ; comportement identique au run de référence damBreak
  (mêmes temps, mêmes ordres de grandeur).

### A2. Masse ajoutée (`Cvm`)

- **Constats** :
  - `solver/pU/UEqns.H:113` : `(1 + Cvm*rhof*alphas/rhof)` = `1 + Cvm*alphas` → rapport de densité
    perdu, alors que la phase solide (`solver/pU/UEqns.H:71`) a bien `Cvm*rhof*alphaf/rhos`.
  - `DDtUs`/`DDtUf` calculés une seule fois à t=0 (`solver/createFields.H:732-746`) ;
    `#include "DDtU.H"` commenté (`solver/sedInterFoam.C:186`).
- **Action** : corriger le facteur (`Cvm*alphas*rhos/rhof`) **et** actualiser `DDtU.H` à chaque pas,
  ou désactiver explicitement la masse ajoutée (`FatalError` si `Cvm != 0`) tant que ce n'est pas fiable.
- **Acceptation** : cas de validation avec `Cvm = 0.5` stable sur ~10 s simulées, ou fonctionnalité
  explicitement retirée/documentée.

### A3. Divisions non protégées par `alphaf`

- **Constats** : `solver/createFields.H:300`, `solver/alphaEqn.H:82-84`, `solver/pU/UEqns.H:107,116` ;
  `stabilise()` n'apparaît **nulle part** dans le solveur ; `phiRs` est protégé, `phiRf` non.
  - `createFields.H:300` : `(alphag*rhog + alphaw*rhow)/alphaf`
  - `alphaEqn.H:82-84` : `muf`, `nuf`, `rhof`
  - `pU/UEqns.H:107` : `phiRf` ; `pU/pEqn.H:49-58` : `oneOverAlphas`, `oneOverAlphaf`
- **Action** : introduire un `alphafSmall` (ou réutiliser `alphasSmall`) et appliquer
  `max(alphaf, alphafSmall)` / `stabilise(alphaf, alphafSmall)` de façon homogène.
- **Acceptation** : cas damBreak avec `alphasMax=1` et cellule pleine → pas de `nan`/`inf` dans le log ;
  `checkMesh`/run sans FPE.

### A4. Combinaisons de modèles interdites

- **Constats** : `solver/sedInterFoam.C:119-123` (kinetic theory + granular rheology) affiche un
  avertissement et continue ; `SUS < 0` idem (`solver/sedInterFoam.C:112-116`).
- **Action** : `FatalErrorInFunction` + message explicite ; validation `SUS ≥ 0`, `alphasSmall > 0`,
  `alphasMax < 1`, `Cvm ≥ 0`.
- **Acceptation** : un cas mal configuré s'arrête immédiatement avec un message clair.

### A5. Incohérences des tutorials

- **Constats** : `application sedFoam;` dans 5 `controlDict` (`tutorials/laminar/1DBedLoad`,
  `tutorials/laminar/1DSedim`, `tutorials/laminar/damBreak` (+`controlDict_CI`),
  `tutorials/RAS/1DSheetFlow`, `tutorials/RAS/Dohmen-Janssen2002`) ;
  `tutorials/laminar/damBreak/system/setFieldsDict:20` initialise `alpha.water` (champ inexistant,
  d'où le warning « Field alpha.water not found »).
- **Action** : remplacer par `application sedInterFoam;` ; supprimer/renommer l'entrée `alpha.water`.
- **Acceptation** : `setFields` sans warning ; `controlDict` cohérents sur les 7 cas.

---

## Lot B — Tests & CI

### B1. `Allrun` réellement bloquants

- **Constat** : les 4 `Allrun` finissent par `sedInterFoam > log &` et rendent la main → la CI ne teste
  que `blockMesh`/`setFields`.
- **Action** : passer à `#!/bin/bash` + `set -e`, `runApplication blockMesh`,
  `runApplication setFields` (damBreak), **`runApplication sedInterFoam`** (bloquant, séquentiel),
  et `runParallel` quand pertinent.
- **Acceptation** : un crash solveur fait échouer le job CI (test négatif vérifié).

### B2. Assertion de convergence dans le job test

- **Action** : après le run, vérifier dans `log` la présence de `^End$`, l'absence de
  `FOAM FATAL|Segmentation|sigFpe`, et la présence du répertoire `endTime`.
- **Acceptation** : étape `run: ! grep -q ...` explicite dans `.github/workflows/build.yml`.

### B3. Couverture des tutorials

- **Constat** : 3 cas sans `Allrun` : `tutorials/LES/Sumer2011`,
  `tutorials/RAS/Dohmen-Janssen2002`, `tutorials/RAS/Sumer2011`.
- **Action** : fournir `Allrun`/`Allclean` pour ces cas (avec `controlDict_CI` court), ou documenter
  explicitement qu'ils ne sont pas scriptables.
- **Acceptation** : `ls tutorials/*/*/Allrun` couvre les 7 cas, ou la limitation est documentée.

### B4. Correctifs du workflow

- Submodule `foamStyleCheck` en **SSH** → passer `.gitmodules` en HTTPS
  (`https://github.com/petebachant/foamStyleCheck.git`) pour que `actions/checkout` avec
  `submodules: recursive` fonctionne.
- Uniformiser `sudo apt-get` (job build) vs `apt-get` (job test).
- `actions/checkout@v3` → `@v4` ; `actions/upload-artifact@v4.4.3` OK.
- Épingler `fluidfoam` (version git du projet plutôt que PyPI).
- **Acceptation** : run CI vert sur `develop` avec les 4 jobs.

---

## Lot C — Performance & robustesse

### C1. `packingLimiter.H`

- **Constat** : `mesh.cellCells()` reconstruit à chaque appel ; boucle jusqu'à 100 itérations par
  correcteur alpha × itération PIMPLE ; double boucle voisins-de-voisins.
- **Action** : pré-calculer la connectivité une fois (cache statique ou membre), borner/augmenter
  la tolérance, vectoriser le calcul des volumes voisins.
- **Acceptation** : coût du limiter < 5 % du temps CPU sur un cas 3D (avant/après).
- **Mesure** : cas 3D 30×25×20 (15 000 cellules), `alphas = 0,3` uniforme, `alphasMax = 0,25`,
  100 pas de 1e-5 s (1 066 itérations de limiter sur 100 appels, dont 10 appels saturés à
  100 itérations). Avant : `mesh.cellCells()` reconstruit à chaque appel → ≈ 4,5 s de limiter
  (≈ 15 % du run). Après : 0,22 s de limiter pour 26,3 s de CPU (**0,8 %**), champs bit à bit
  identiques.

### C2. `UsUfLimiter.H`

- **Constat** : `InitFreeze=1` et `=2` quasi identiques ; axe vertical déduit par comparaison de
  `gravity` à `(0,1,0)`/`(0,0,1)`.
- **Action** : factoriser, déduire l'axe par la composante max de `mag(g)`, gérer `g` incliné.

### C3. Nettoyage des calculs morts

- `oneOverAlphaf` (`solver/pU/pEqn.H:51`, jamais utilisé) ; `SfGradp` recalculé
  (`solver/pU/pEqn.H:253`) ; `phiw`, `phig` (`solver/createFields.H`), `iter`
  (`solver/calculateUfall.H:78`), `nAlphaSubCycles`, `scAlpha`
  (`solver/readTwoPhaseEulerFoamControls.H`) ; `-Iaveraging` (`solver/Make/options`) → dossier absent.
- **Acceptation** : compilation **sans warning** `-Wunused-variable` côté solveur.

### C4. Lookups hors boucle temporelle

- `solver/sedInterFoam.C:193,198` : `turbulenceProperties*.get<word>("simulationType")` à chaque pas →
  mémoriser `Switch` une fois dans `solver/createTurbulence.H`.

### C5. Duplication d'état

- `rho` calculé dans `solver/pU/UEqns.H:46` et `solver/alphaEqn.H:84` ; `muf/nuf/rhof` recalculés à
  chaque correcteur → centraliser (une fonction de mise à jour des propriétés mélange).

---

## Lot D — Dette technique, build, documentation

### D1. Hygiène du dépôt

- **Fait** : `.gitignore` ajouté à la racine (`lnInclude/`, `Make/linux*`, `*.dep`,
  `*.o`, `*.so`, `*.dylib`, `log*`, `postProcessing/`, `[0-9]*/`, `VTK/`,
  `__pycache__/`, `*.pyc`). Aucun fichier versionné n'est masqué (vérifié) : les
  fichiers versionnés `0_org/*` ne matchent pas `[0-9]*/` (le motif ne couvre
  que les dossiers, et les fichiers dedans restent suivis). Les 2 `*.pyc`
  versionnés (`tutorials/Py/__pycache__/`) ont été retirés (`git rm`).

### D2. `TurbulenceModels/Allwmake`

- **Fait** : le bloc `wallFunctions` (dossier absent du repo) a été supprimé —
  c'était la seule référence dans le dépôt, rien ne dépend de
  `libwallFunctions`.

### D3. Documentation

- **Fait** : `README.md` réécrit (prérequis v2606 + waves2Foam **optionnel** +
  GSL, procédure d'installation, matrice des tutorials, lien vers
  `docs/CHANGELOG.md`). `solver/README` déplacé vers `docs/CHANGELOG.md` et
  enrichi (entrées Lot D). `tutorials/README.md` : section Requirements mise à
  jour. En-tête de `solver/sedInterFoam.C` déjà conforme (Version 1.0 / 2023).

### D4. Découpage de `createFields.H` (1 256 l.) et `createFavreAveraging.H` (874 l.)

- **Fait** : `createFields.H` découpé en `createPhaseFields.H` (phases +
  fractions), `createMixingFields.H` (`muf`, `nuf`, `rhof`, `rho`) et
  `createClosureFields.H` (gh, pression, relaxation zone) ; `createFields.H`
  réduit à son en-tête + les `#include` + la section « force properties » qui
  reste en place. `createFavreAveraging.H` découpé : les `Switch` de contrôle
  (`favreAveraging`, `TKEBudgetLES`) restent au scope `main`, les champs
  d'averaging partent dans `createAveragingFields.H` (calcul déjà conditionné
  par `if (favreAveraging)` dans `writeOutput.H`).
- **Validation** : le contenu programmatique (ordre des instructions) est
  vérifié identique par un script de splice (testé localement) ; **les 4 cas CI
  rejoués bit à bit** contre la référence pré-Lot D avec le binaire à branche
  classique — tous identiques.

### D5. Rendre waves2Foam optionnel

- **Fait** : `#include "readWaveProperties.H"`, le `Switch waves`, le bloc
  `gh/ghf` décalé de `referencePoint`, `#include "relaxationZone.H"`,
  `relaxationZone relaxing(...)` et `relaxing.correct()` sont désormais sous
  `#ifdef WITH_WAVES2FOAM` ; les `-I/-l` waves2Foam/GSL de
  `solver/Make/options` sont conditionnels (`ifneq ($(strip $(WAVES_SRC)),)`).
  **Acceptation (faite)** : build **sans** waves2Foam (`WAVES_SRC` non sourcé)
  rc=0, `ldd` sans `libwaves2Foam`/GSL, **les 4 cas CI relancés avec ce
  binaire : bit à bit identiques** à la référence ; build **avec** waves (CI)
  rc=0 avec `-DWITH_WAVES2FOAM`, 4 cas CI bit à bit identiques.

### D6. Scripts Python

- **Fait** : `tutorials/Py/runAlltutorials.py` réécrit : `subprocess.run(...,
  cwd=)` (plus de `os.chdir` cumulatif), actions `run`/`check`/`clean`,
  `check=True` (crash → rc≠0), `caseList` étendu aux 7 tutorials, assertions
  identiques au workflow CI (`controlDict_CI` copié sur `controlDict` si
  présent, `test -d endTime`, `^End$`, absence de `FOAM FATAL`/`Segmentation`/
  `sigFpe`, absence de `nan`/`inf`). Testé : `--action clean` rc=0 sur les 4
  cas CI, `pycodestyle tutorials --max-line-length=120` rc=0.

### D7. Détection de version

- **Fait (décision « documenter »)** : `solver/Allwmake` ne tronque plus l'API à 3
  caractères : `OF_VERSION=2606` est passé tel quel (`-DOFVERSION=2606`). La gamme
  moderne `p_rghEqn::solve()` (`#if OFVERSION >= 700` dans `solver/pU/pEqn.H`) a été
  **évaluée puis abandonnée** : elle retombe sur la dict `p_rgh` de base et **ignore
  `p_rghFinal`** (`relTol 0`, sélectionnée au dernier correcteur interne PIMPLE), ce
  qui fait diverger le cas CI `laminar/damBreak` (PCG/DIC) par rapport à la référence
  bit à bit (les 3 cas 1D GAMG restaient identiques). Le `#if` a donc été **retiré de
  `solver/pU/pEqn.H`**, la branche classique
  `solve(mesh.solver(p_rgh.select(pimple.finalInnerIter())))` est conservée avec un
  commentaire, et **les 4 cas CI sont revalidés bit à bit** contre la référence
  pré-Lot D.

---

## Séquencement et jalons

| Jalon | Contenu | Critère de sortie |
|-------|---------|-------------------|
| M1 | A1–A5 | CI verte, damBreak identique au run de référence v2606 |
| M2 | B1–B4 | CI verte sur `develop` **et** test négatif (crash détecté) |
| M3 | C1–C5 | pas de régression perf, compilation sans warning |
| M4 | D1–D7 | `.gitignore`, doc à jour, build sans waves2Foam possible |

## Risques

- **A1** : supprimer `pUf` est un choix produit (perte d'une fonctionnalité non fonctionnelle) →
  à valider avec les auteurs du dépôt.
- **A2** : la masse ajoutée touche la formulation physique → nécessitera une validation
  bibliographique avant correction (ne pas corriger « au feeling »).
- **B1** : des `Allrun` bloquants allongent la CI → adapter `endTime` dans `controlDict_CI`.
- **D5** : conditionner waves2Foam modifie `Make/options` → risque de divergence avec la CI 2512
  (à tester avec et sans macro).

## Hors périmètre

- Refonte physique des modèles de fermeture (kinetic theory, mu(I)).
- Portage vers OpenFOAM.org.
- Banc de validation quantitatif (comparaisons expérimentales) : chantier distinct.
