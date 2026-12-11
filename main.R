library(tidyverse)

list.files("R", pattern = "\\.R$", full.names = TRUE) %>%
  walk(source, encoding = "UTF-8")
# -----------------------------------------------------------------------------
# Paramètres
# -----------------------------------------------------------------------------
chemin_series     <- "../Parsing_MEDIC_AM_data/outpout/series"   # séries écrites par l'autre dépôt
mesure            <- "nb_boite_par_jour"                         # boîtes / jours calendaires de la période
frequences        <- c("mois", "trimestre", "semestre")
# ATC modélisés : prednisolone, lithium, quétiapine, méthylphénidate, valsartan seul.
# La prednisone (H02AB07) reste dans le parsing mais n'est pas modélisée.
atc_modeles       <- c("H02AB06", "N05AN01", "N05AH04", "N06BA04", "C09CA03")
min_jours_rupture <- 1        # jours de rupture minimaux pour qu'une période soit "en rupture"
split             <- "premiere_rupture"   # ou une date fixe, ex. "2022-01-01"
date_defaut       <- "2022-01-01"         # ATC sans rupture, ou première rupture trop précoce
min_train_annees  <- 3

# -----------------------------------------------------------------------------
# 1. Données
# -----------------------------------------------------------------------------
series <- frequences %>% set_names() %>%
  map(~ read_series(.x, chemin_series = chemin_series, mesure = mesure) %>% filter(code_atc %in% atc_modeles))

# Ruptures : dernière version de data/Dates_ruptures_v*.xlsx. Sans fichier, les
# modèles tournent quand même (découpage à date_defaut) et seules les erreurs de
# prévision des prétraitements sont calculées.
avec_ruptures <- length(list.files("data", pattern = "^Dates_ruptures_v.*\\.xlsx$")) > 0
ruptures <- if (avec_ruptures) {
  read_ruptures(dir = "data", atc_suivis = atc_modeles)
} else {
  message("Aucun fichier de ruptures : évaluation des prévisions seulement.")
  tibble(rupture_id = character(), code_atc = character(), date_debut_rupture = as.Date(character()),
         date_fin_rupture = as.Date(character()), Type = character())
}
periodes_ref <- get_periodes_reference("config/periodes_reference.csv")
parametres   <- read_csv("config/parametres_mp.csv", comment = "#", show_col_types = FALSE)

# -----------------------------------------------------------------------------
# 2. Matrix Profile, avec ou sans prétraitement de la série
#    - toutes les configurations de config/parametres_mp.csv, avec et sans COVID
#      dans l'apprentissage ;
#    - prétraitements (R/pretraitement.R) : aucun, résidus SARIMA, résidus STL + ETS,
#      série désaisonnalisée STL. Les séries prétraitées ne sont analysées qu'en
#      normalisation brute.
# -----------------------------------------------------------------------------
resultats <- run_grille_mp(
  series, ruptures, parametres, periodes_ref,
  modes = "ab", exclure_covid = c(FALSE, TRUE),
  pretraitements = pretraitements_defaut, normalisations_pretraitement = "brute",
  split = split, date_defaut = date_defaut, min_train_annees = min_train_annees
)

# Qualité des prétraitements (sorties "residus") : erreur de prévision à un pas sur le test
erreurs <- erreurs_pretraitement(resultats, periodes_ref)
print(erreurs %>% group_by(pretraitement, freq) %>%
        summarise(mape_moyen = mean(mape), .groups = "drop") %>%
        arrange(freq, mape_moyen), n = 50)

# -----------------------------------------------------------------------------
# 3. Évaluation contre les ruptures
# -----------------------------------------------------------------------------
evaluation <- NULL
if (avec_ruptures) {
  evaluation <- evaluer_modeles(resultats, ruptures, min_jours_rupture = min_jours_rupture,
                                signaux = c("anomalie_basse", "signal_persistant"))
  print(evaluation$resume, n = 80, width = Inf)
}

# -----------------------------------------------------------------------------
# 4. Sorties
# -----------------------------------------------------------------------------
dir.create("outpout/resultats", showWarnings = FALSE, recursive = TRUE)
saveRDS(resultats, "outpout/resultats/resultats.rds")
write_csv(resultats, "outpout/resultats/resultats.csv", na = "")
write_csv(attr(resultats, "splits"), "outpout/resultats/splits_mp.csv", na = "")
write_csv(erreurs, "outpout/resultats/erreurs_pretraitement.csv", na = "")
if (!is.null(evaluation)) {
  write_csv(evaluation$par_atc, "outpout/resultats/evaluation_par_atc.csv", na = "")
  write_csv(evaluation$resume, "outpout/resultats/evaluation_resume.csv", na = "")
}

# Un PDF par variante et fréquence (une page par ATC)
sauver_graphiques(resultats, ruptures, periodes_ref, dir = "outpout/graphiques",
                  y_lab = "Boîtes délivrées / jour")
