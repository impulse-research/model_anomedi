# Détection de ruptures Medic'AM — Matrix Profile avec prétraitement des séries

Ce dépôt teste des modèles de détection de ruptures d'approvisionnement sur les séries de dispensation **Medic'AM**. Les séries sont produites par le dépôt `Parsing_MEDIC_AM_data`.

Le détecteur est le **Matrix Profile** (détection de motifs inédits). Il est appliqué sur 5 ATC (prednisolone H02AB06, lithium N05AN01, quétiapine N05AH04, méthylphénidate N06BA04, valsartan C09CA03), au mois, au trimestre et au semestre, soit :

* à la **série observée** (sans prétraitement) ;
* à une **série prétraitée**, dont la tendance et/ou la saison ont été retirées : résidus d'un SARIMA, résidus d'un STL + ETS, ou série désaisonnalisée par STL.

La prednisone (H02AB07) reste dans le dépôt de parsing mais n'est pas modélisée. Les résultats suivent un **format commun** : d'autres modèles (ETS, …) pourront être ajoutés puis évalués et tracés avec les mêmes fonctions.

---

## Structure

```text
.
├── R/
│   ├── import.R        # séries, ruptures (dernière version du fichier), périodes de référence
│   ├── modele_mp.R     # Matrix Profile (implémentation native), découpage apprentissage / test
│   ├── pretraitement.R # prétraitements avant détection : résidus SARIMA / STL + ETS, série désaisonnalisée STL
│   ├── evaluation.R    # sensibilité, délai, fausses alertes, précision / rappel par période
│   └── graphiques.R    # graphique commun à tous les modèles (PDF)
├── rapport/
│   └── rapport_comparaison.qmd  # rapport HTML de comparaison (Quarto)
├── config/
│   ├── periodes_reference.csv   # période COVID (dates à ajuster)
│   └── parametres_mp.csv        # configurations du Matrix Profile
├── data/
│   └── Dates_ruptures_v<version>.xlsx   # non versionné
├── outpout/            # résultats, évaluations, graphiques, journaux (non versionné)
└── main.R
```

## Prérequis

```r
install.packages(c("tidyverse", "readxl", "stringi", "patchwork", "forecast",
                   "quarto", "plotly", "DT", "htmltools"))
```

Le rapport HTML demande aussi l'outil **Quarto** (fourni avec RStudio depuis 2022.07, sinon <https://quarto.org>). Sans Quarto, `main.R` tourne quand même et signale que le rapport n'est pas généré.

Les séries doivent avoir été écrites par `main.R` du dépôt `Parsing_MEDIC_AM_data`, dans `outpout/series/atc_mois.rds`, `atc_trimestre.rds` et `atc_semestre.rds`. Par défaut, les deux dépôts sont côte à côte :

```text
parent/
├── Parsing_MEDIC_AM_data/
└── <ce dépôt>/
```

---

## Utilisation

Ajuster les paramètres en tête de `main.R`, puis lancer le script :

```r
chemin_series     <- "../Parsing_MEDIC_AM_data/outpout/series"
mesure            <- "nb_boite_par_jour"     # boîtes / jours calendaires
atc_modeles       <- c("H02AB06", "N05AN01", "N05AH04", "N06BA04", "C09CA03")
frequences        <- c("mois", "trimestre", "semestre")
min_jours_rupture <- 1                       # jours de rupture minimaux pour qu'une période soit "en rupture"
split             <- "2022-01-01"            # découpage commun, ou "premiere_rupture"
date_defaut       <- "2022-01-01"
min_train_annees  <- 3
quantiles_seuil   <- c(0.80, 0.90, 0.95)     # seuils du MP testés (NULL : config/parametres_mp.csv)
generer_pdf       <- TRUE                    # un PDF par variante et fréquence
generer_rapport   <- TRUE                    # rapport HTML (Quarto)
```

**Sorties :**

| Fichier | Contenu |
|---|---|
| `outpout/resultats/resultats.rds` / `.csv` | Résultats au format commun, toutes variantes (avec et sans prétraitement) |
| `outpout/resultats/erreurs_pretraitement.csv` | Qualité des prétraitements « résidus » : erreur de prévision à un pas sur le test (MAPE, MdAPE), sans besoin des ruptures |
| `outpout/resultats/splits_mp.csv` | Date de fin d'apprentissage par ATC et variante, et sa justification |
| `outpout/resultats/evaluation_par_atc.csv` | Évaluation par ATC (si un fichier de ruptures est présent) |
| `outpout/resultats/evaluation_resume.csv` | Évaluation agrégée par variante, fréquence, jeu de ruptures et signal |
| `outpout/graphiques/<freq>_<variante>.pdf` | Un PDF par variante, une page par ATC |
| `outpout/rapport_comparaison.html` | Rapport de comparaison interactif, un seul fichier autonome (section 6). **Non diffusable** : il contient les dates de rupture |
| `outpout/resultats/ruptures.rds`, `periodes_ref.rds` | Données lues par le rapport |
| `outpout/logs/ruptures_ignorees.csv` | Ruptures non rattachées : molécule inconnue, ATC non suivi, sans date… |

---

## 1. Données

### Séries : `read_series(freq, chemin_series, mesure)`

* Lit `atc_<freq>.rds` et renvoie `code_atc, libelle, freq, periode, date, valeur, nb_jours`.
* La mesure par défaut est `nb_boite_par_jour` : boîtes / nombre de jours de la période, années bissextiles comprises.
* Les **périodes incomplètes** (dernier trimestre ou semestre en cours) sont retirées par défaut (`exclure_incompletes = TRUE`).

### Ruptures : `read_ruptures(dir = "data", atc_suivis)`

* **Fichier :** la dernière version de `Dates_ruptures_v<version>.xlsx` est prise automatiquement (`derniere_version_ruptures()`). Les versions sont comparées comme des numéros : v10 > v9, v2.1 > v2. Les fichiers temporaires d'Excel sont ignorés.
* **Onglet `rupture` :** `rupture_id`, la colonne de molécule (repérée par élimination, quel que soit son en-tête), `date_debut_rupture`, `date_fin_rupture`, et `source_id`, `source_id2`, … `source_idn`.
* **Onglet `sources` :** `source_id` → `classification`.
* **Onglet `molecules` :** `dci` → `code_atc`. La comparaison se fait sans accents ni casse. Une DCI liée à plusieurs ATC applique la rupture à chacun.
* **`Type` :** « Rupture confirmée » si **au moins une** source est classée `rupture confirmee`, sinon « Rupture non confirmée ».
* **`niveau_max` :** classification la plus forte parmi les sources (confirmée > tension d'approvisionnement > risque de rupture > autre). `remise a disposition` ne compte pas comme signal.
* **Rupture sans date de fin :** elle est considérée en cours jusqu'à aujourd'hui (`date_fin_defaut`).

### Ruptures par période : `ruptures_par_periode(ruptures, dates, freq, min_jours_rupture)`

Une période est « en rupture » si elle contient **au moins `min_jours_rupture` jours** de rupture. Les jours couverts par plusieurs ruptures ne comptent qu'une fois.

### Périodes de référence : `config/periodes_reference.csv`

Elles contiennent par défaut la période COVID, large : **1er mars 2020 → 30 juin 2021** (du premier confinement à la fin du troisième et à la levée du couvre-feu). Ces dates sont à ajuster.

---

## 2. Matrix Profile

Le **Matrix Profile** (MP) mesure, pour chaque fenêtre de *m* périodes, la distance à la fenêtre la plus ressemblante. Une valeur élevée signale un motif inédit.

* **Mode `"ab"` (défaut) :** chaque fenêtre de la période de test est comparée aux seules fenêtres de l'apprentissage. Le **seuil** est le quantile (95 % par défaut) du MP de l'apprentissage contre lui-même. Le mode `"self"` correspond à l'auto-jointure classique sur toute la série (comme `tsmp::tsmp(x, window_size = m)`).
* **Normalisation `"z"` :** chaque fenêtre est centrée-réduite, ce qui compare des **formes**. Une baisse durable de niveau peut passer inaperçue, puisque le niveau est effacé.
* **Normalisation `"brute"` :** distance sur les valeurs, donc **sensible au niveau**.
* **Date d'un score :** c'est celle de la **fin de la fenêtre**. Le score n'utilise que le passé, ce qui donne un délai de détection réaliste.
* **`anomalie_basse` :** score > seuil **et** fenêtre en moyenne plus basse que sa plus proche voisine.
* **`signal_persistant` :** au moins `n_persistance` anomalies consécutives.
* **Implémentation native**, sans `tsmp`. Les séries étant courtes (≤ 130 points), le calcul exact est instantané. Cela donne aussi la jointure apprentissage → test, le seuil calibré sur l'apprentissage et la normalisation brute.

### Configurations : `config/parametres_mp.csv`

| freq | m | normalisation | quantile_seuil | n_persistance |
|---|---|---|---|---|
| mois | 3, 6, 12 | z, brute | 0.95 | 3 |
| trimestre | 4 | z, brute | 0.95 | 2 |
| semestre | 4 | z, brute | 0.95 | 2 |

Une ligne correspond à une configuration. Chaque configuration est lancée **avec et sans** les périodes COVID dans l'apprentissage (`exclure_covid = c(FALSE, TRUE)`). Le nom de variante est de la forme `MP ab m=6 brute sans-covid`.

**Grille de seuils :** `run_grille_mp(quantiles_seuil = c(0.80, 0.90, 0.95))` remplace la colonne `quantile_seuil` du fichier et lance chaque configuration à chacun des seuils. Le nom de variante prend alors le suffixe `q80`, `q90`, `q95` (ex. `MP ab m=12 brute sans-covid q90 | STL+ETS residus`). Un seuil plus bas donne plus d'alertes : plus de détections, mais aussi plus de fausses alertes.

> **Semestre :** environ 22 points de 2015 à 2025, donc peu de fenêtres d'apprentissage. Les résultats sont fragiles.

### Découpage apprentissage / test : `choisir_split()`

* **`split = "premiere_rupture"` :** l'apprentissage s'arrête juste avant la période contenant la **première rupture** de l'ATC (tous types). Aucune rupture n'est donc vue à l'entraînement.
* **Repli sur `date_defaut` :** si l'ATC n'a pas de rupture, ou si sa première rupture laisse moins de `min_train_annees` ans (ou moins de 2m+1 points) d'apprentissage. La raison est indiquée dans `split_source`. Les ruptures restées dans l'apprentissage sont comptées dans `n_ruptures_apprentissage`.
* **`split = "2022-01-01"` (défaut de `main.R`) :** date fixe pour tous les ATC et toutes les fréquences. Les fréquences sont ainsi évaluées sur les mêmes ruptures. Les ruptures antérieures restent dans l'apprentissage.

### Lancer une grille : `run_grille_mp()`

```r
resultats <- run_grille_mp(series, ruptures, parametres, periodes_ref,
                           modes = "ab", exclure_covid = c(FALSE, TRUE),
                           split = "premiere_rupture", date_defaut = "2022-01-01")
```

---

## 2 bis. Prétraitement avant détection : `R/pretraitement.R`

Sur la série observée, le Matrix Profile voit la tendance et la saison. Comme une série en hausse n'est jamais « basse », les ruptures passent inaperçues. Le prétraitement transmet au détecteur une série débarrassée de ces composantes. La série observée reste dans `observes` ; la série vue par le MP est dans `serie_detectee`.

| `pretraitement` | `sortie` | Série transmise au Matrix Profile | Suffixe de variante |
|---|---|---|---|
| `aucun` | — | Série observée (comportement historique) | aucun |
| `SARIMA` | `residus` | log observé − log prévu à un pas (`auto.arima` saisonnier) | `\| SARIMA residus` |
| `STL + ETS` | `residus` | log observé − (saison STL + prévision ETS à un pas) | `\| STL+ETS residus` |
| `STL + ETS` | `cvs` | log observé − saison STL (tendance + reste : le niveau est conservé) | `\| STL cvs` |

* **Résidus :** tendance et saison sont retirées, il ne reste que l'imprévu.
* **Série désaisonnalisée (`cvs`) :** seule la saison est retirée. Une baisse durable du niveau reste visible.
* **Pas de fuite d'information :** les paramètres (SARIMA, STL, ETS) sont estimés sur l'apprentissage seul, puis appliqués sans réestimation à toute la série. Les prévisions de test n'utilisent que le passé. La saison STL du test est celle du dernier cycle appris.
* **Estimation (`pretraiter_serie()`) :** log ; périodes de référence (COVID) interpolées dans l'apprentissage ; valeurs aberrantes de l'apprentissage remplacées (`forecast::tsclean`, option `nettoyer_aberrants`).
* **Série transmise :** elle est calculée sur le log **observé**, COVID et valeurs aberrantes compris. L'option `exclure_covid` du MP garde donc son sens.
* **Normalisation :** les séries prétraitées ne sont analysées qu'en normalisation **brute** (`normalisations_pretraitement = "brute"`). La normalisation `z` effacerait la baisse de niveau des résidus qu'on cherche à détecter.

```r
resultats <- run_grille_mp(series, ruptures, parametres, periodes_ref,
                           pretraitements = pretraitements_defaut,     # table pretraitement, sortie
                           normalisations_pretraitement = "brute")
erreurs_pretraitement(resultats, periodes_ref)   # MAPE / MdAPE à un pas des sorties "residus"
```

Exemple de nom de variante : `MP ab m=12 brute sans-covid | STL+ETS residus`.

**Sans fichier de ruptures,** `main.R` tourne quand même : découpage à `date_defaut`, et seules les erreurs de prévision des prétraitements sont produites.

> Qualité de prévision à un pas, mesurée lors d'un essai précédent (découpage 2023-01, test 2023-2025, MAPE moyen sur les 5 ATC) : au mois, SARIMA 6,0 % et STL + ETS 6,5 % ; au trimestre, 3,6 % et 4,8 % ; au semestre, 3,9 % et 4,8 %. Le naïf saisonnier faisait 9 à 11 %.

---

## 3. Format commun des résultats

C'est ce format qui permet de comparer les modèles : tout nouveau modèle doit le produire.

| Colonne | Description |
|---|---|
| `modele`, `variante` | Nom du modèle, et de la configuration |
| `freq`, `code_atc`, `libelle`, `date`, `periode` | Série et période |
| `phase` | `"apprentissage"` ou `"test"` |
| `observes` | Valeur observée |
| `serie_detectee` | Série vue par le détecteur (= `observes` sans prétraitement, échelle log sinon) |
| `predits` | Prévision à un pas du prétraitement (sorties `residus`), NA sinon |
| `ic_inf`, `ic_sup` | Intervalle, si le modèle en fournit (NA pour le Matrix Profile) |
| `desaisonnalisee` | Série désaisonnalisée STL, à l'échelle d'origine (prétraitement `STL + ETS`), NA sinon |
| `score`, `seuil` | Score d'anomalie et seuil |
| `anomalie_basse`, `signal_persistant` | Alertes (`TRUE` / `FALSE`) |
| `date_split`, `split_source` | Découpage utilisé |

Les colonnes propres au Matrix Profile s'y ajoutent : `mode`, `m`, `normalisation`, `exclure_covid`, `quantile_seuil`, `n_persistance`, `pretraitement`, `sortie_pretraitement`, `specification` (modèle de prétraitement estimé), `sens`, `n_ruptures_apprentissage`.

---

## 4. Évaluation : `evaluer_modeles(resultats, ruptures, min_jours_rupture, avance_periodes)`

L'évaluation porte sur la **phase de test seulement**, avec **deux jeux** de ruptures : `confirmees` (confirmées seules) et `toutes`. Les deux signaux sont évalués séparément : `anomalie_basse` et `signal_persistant`.

| Indicateur | Définition |
|---|---|
| `sensibilite` | Ruptures détectées / ruptures. Une rupture est détectée si une alerte tombe entre `avance_periodes` périodes avant son début et sa fin. |
| `delai_median_jours` | Première alerte − début de la rupture. Une valeur négative signifie une alerte anticipée. Les dates d'alerte sont des débuts de période. |
| `fausses_alertes_par_an` | Suites d'alertes consécutives ne touchant aucune rupture (tous types), par année de test |
| `precision_periodes`, `rappel_periodes` | Au niveau des périodes en rupture (`min_jours_rupture`). Pour le jeu `confirmees`, les périodes en rupture non confirmée sont retirées du calcul. |

`$par_atc` donne le détail par ATC, `$resume` l'agrégat par variante × fréquence × jeu × signal.

---

## 5. Graphiques : `graphique_modele()` et `sauver_graphiques()`

```r
r <- resultats %>% filter(variante == "MP ab m=6 brute avec-covid | STL+ETS residus", freq == "mois")
graphique_modele("N05AH04", r, ruptures, periodes_ref)

sauver_graphiques(resultats, ruptures, periodes_ref, dir = "outpout/graphiques")
```

Le graphique reprend la mise en forme du modèle ETS 1 :
* en fond, la période COVID et les ruptures (confirmées en rouge, non confirmées en bleu) ;
* la série observée ;
* avec prétraitement : la prévision à un pas (tirets noirs, sorties `residus`) et la série désaisonnalisée STL (vert), à l'échelle d'origine ; l'intervalle si le modèle en fournit ;
* les anomalies basses (petits points rouges) et les signaux persistants (gros points).

Avec prétraitement, un **panneau intermédiaire** montre la série transmise au Matrix Profile (résidus ou série désaisonnalisée, en log), avec la spécification du modèle estimé. Le **dernier panneau** montre le score du Matrix Profile et son seuil. Une ligne pointillée verticale marque le début du test.

---

## 6. Rapport HTML : `rapport/rapport_comparaison.qmd`

Rendu par `main.R` (`generer_rapport = TRUE`) dans `outpout/rapport_comparaison.html`, avec le package R `quarto` s'il est installé, sinon directement avec l'outil `quarto`. Les messages de Quarto sont affichés : en cas d'erreur, ils indiquent le bloc fautif du `.qmd`. C'est un fichier unique, autonome et lisible hors ligne. Il peut aussi être rendu à la main après un `main.R` :

```r
quarto::quarto_render("rapport/rapport_comparaison.qmd",
                      execute_params = list(dir_resultats = normalizePath("outpout/resultats")))
```

Contenu :
* **Synthèse :** nombre de variantes, ruptures, meilleure variante par fréquence, avertissement si le découpage diffère selon la fréquence ;
* **Sensibilité contre fausses alertes / an :** un point par variante, couleur = prétraitement ; des traits gris relient les seuils d'une même configuration (courbe de compromis) ; un onglet par jeu de ruptures et signal ;
* **Tableau des évaluations :** triable ; la recherche accepte plusieurs mots (ex. `mois SARIMA q90`) ;
* **Sensibilité par ATC :** carte de chaleur variante × ATC ;
* **Fréquence des alertes :** calculée sans les ruptures, donc disponible même sans fichier de ruptures ;
* **Vue par ATC :** un onglet par fréquence puis par ATC. En haut, la série, avec les prévisions à un pas et la série désaisonnalisée à afficher depuis la légende. En bas, une ligne par variante avec ses alertes. En fond, COVID et ruptures ;
* **Qualité des prétraitements** (MAPE) et **découpages**.

Les sections d'évaluation n'apparaissent que si un fichier de ruptures est présent.

---

## Ajouter un modèle

1. Écrire une fonction qui renvoie le **format commun** (section 3) pour un ATC, une fréquence et un découpage. `choisir_split()` peut être réutilisée pour avoir les mêmes découpages que le Matrix Profile.
2. Empiler ses résultats avec ceux du Matrix Profile : `bind_rows(resultats_mp, resultats_autre)`. Un nouveau détecteur peut réutiliser `transformer_serie()` pour travailler sur les mêmes séries prétraitées.
3. `evaluer_modeles()` et `sauver_graphiques()` fonctionnent sans modification.
