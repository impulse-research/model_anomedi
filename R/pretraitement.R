# =============================================================================
# Prétraitement des séries avant les modèles de détection (Matrix Profile)
# =============================================================================
#
# Le Matrix Profile appliqué à la série brute voit la tendance et la saison :
# une série en hausse n'est jamais « basse ». Ce module fournit au détecteur une
# série débarrassée de ces composantes. Options (pretraitement × sortie) :
#
# | pretraitement | sortie    | série transmise au détecteur                        |
# |---------------|-----------|-----------------------------------------------------|
# | "aucun"       | NA        | série observée (comportement historique)            |
# | "SARIMA"      | "residus" | log observé - log prévu à un pas (auto.arima)       |
# | "STL + ETS"   | "residus" | log observé - (saison STL + prévision ETS à un pas)  |
# | "STL + ETS"   | "cvs"     | log observé - saison STL (tendance + reste)         |
#
# - "residus" : tendance et saison retirées, il reste l'imprévu ;
# - "cvs"     : seule la saison est retirée, le niveau est conservé (une baisse
#               durable reste visible).
#
# Pas de fuite d'information : tous les paramètres (SARIMA, STL, ETS) sont estimés
# sur l'apprentissage seul, puis appliqués sans réestimation à toute la série.
# Les prévisions de test n'utilisent que les valeurs passées. La saison STL du
# test est celle du dernier cycle de l'apprentissage.
#
# Prétraitement commun de l'estimation (pretraiter_serie) : log, périodes de
# référence (COVID) interpolées dans l'apprentissage, valeurs aberrantes de
# l'apprentissage remplacées (forecast::tsclean). La série transmise au détecteur
# est en revanche calculée sur le log OBSERVÉ (COVID et aberrants compris) :
# l'option exclure_covid du Matrix Profile garde ainsi son sens.
#
# Dépendance : forecast (Arima, auto.arima, ets, na.interp, tsclean).

.periodicite <- function(freq) c(mois = 12L, trimestre = 4L, semestre = 2L, annee = 1L)[[freq]]

# Indicatrice : la période [date, date + pas[ chevauche une période de référence
.dans_periodes_ref <- function(dates, freq, periodes_ref) {
  if (is.null(periodes_ref) || nrow(periodes_ref) == 0) return(rep(FALSE, length(dates)))
  fin <- as.Date(vapply(dates, function(d) seq(d, by = .pas_freq(freq), length.out = 2)[2], numeric(1)),
                 origin = "1970-01-01") - 1
  vapply(seq_along(dates), function(k) any(dates[k] <= periodes_ref$Fin & fin[k] >= periodes_ref$Debut), logical(1))
}

#' Prétraitements testés par défaut
pretraitements_defaut <- tibble::tribble(
  ~pretraitement, ~sortie,
  "aucun",        NA_character_,
  "SARIMA",       "residus",
  "STL + ETS",    "residus",
  "STL + ETS",    "cvs"
)

#' Libellé court d'un prétraitement (utilisé dans le nom de variante, ASCII)
label_pretraitement <- function(pretraitement, sortie) {
  dplyr::case_when(
    pretraitement == "aucun"                     ~ "brut",
    pretraitement == "SARIMA"                    ~ "SARIMA residus",
    pretraitement == "STL + ETS" & sortie == "residus" ~ "STL+ETS residus",
    pretraitement == "STL + ETS" & sortie == "cvs"     ~ "STL cvs",
    TRUE ~ paste(pretraitement, sortie)
  )
}

#' Prétraitement de l'estimation (un ATC)
#'
#' @param df Série d'un ATC (`date`, `valeur`, `freq`), triée.
#' @param train Indicatrice logique de l'apprentissage.
#' @param periodes_ref Sortie de `get_periodes_reference()`.
#' @param nettoyer_aberrants Remplace les valeurs aberrantes de l'apprentissage (`tsclean`).
#' @return list(y_log, y_log_propre, covid, s) : log observé, log prétraité (apprentissage
#'   interpolé sur les périodes de référence et nettoyé ; test inchangé), indicatrice, périodicité.
pretraiter_serie <- function(df, train, periodes_ref = NULL, nettoyer_aberrants = TRUE) {
  s <- .periodicite(df$freq[1])
  y <- df$valeur
  y[!is.na(y) & y <= 0] <- NA            # log impossible : traité comme manquant
  y_log <- log(y)
  covid <- .dans_periodes_ref(df$date, df$freq[1], periodes_ref)

  # Apprentissage : périodes de référence et manquants interpolés, aberrants remplacés
  yt <- y_log[train]
  yt[covid[train]] <- NA
  yt_ts <- stats::ts(yt, frequency = s)
  yt_ts <- if (nettoyer_aberrants && sum(!is.na(yt)) > 2 * s) {
    forecast::tsclean(yt_ts)
  } else {
    forecast::na.interp(yt_ts)
  }
  y_propre <- y_log
  y_propre[train] <- as.numeric(yt_ts)
  # Test : seuls les manquants sont interpolés (rien n'est corrigé, c'est ce qu'on surveille)
  if (anyNA(y_propre)) y_propre <- as.numeric(forecast::na.interp(stats::ts(y_propre, frequency = s)))

  list(y_log = y_log, y_log_propre = y_propre, covid = covid, s = s)
}

#' Série transmise au détecteur pour un ATC
#'
#' @param df Série d'un ATC (`read_series()`).
#' @param date_split Première date de test.
#' @param pretraitement `"aucun"`, `"SARIMA"` ou `"STL + ETS"`.
#' @param sortie `"residus"` ou `"cvs"` (`"cvs"` : STL + ETS seulement ; ignoré pour `"aucun"`).
#' @param periodes_ref Sortie de `get_periodes_reference()`.
#' @param nettoyer_aberrants Voir `pretraiter_serie()`.
#' @return list(
#'   x       : série transmise au détecteur (échelle log sauf pour "aucun"),
#'   predits : prévision à un pas à l'échelle d'origine (sortie "residus"), NA sinon,
#'   cvs     : série désaisonnalisée à l'échelle d'origine (STL), NA sinon,
#'   desc    : spécification du modèle estimé)
#'   ou NULL si l'estimation échoue.
transformer_serie <- function(df, date_split, pretraitement = c("aucun", "SARIMA", "STL + ETS"),
                              sortie = "residus", periodes_ref = NULL, nettoyer_aberrants = TRUE) {
  pretraitement <- match.arg(pretraitement)
  df <- df %>% arrange(date)
  n <- nrow(df)
  vide <- rep(NA_real_, n)
  if (pretraitement == "aucun") return(list(x = df$valeur, predits = vide, cvs = vide, desc = "aucun"))
  sortie <- match.arg(sortie, c("residus", "cvs"))
  if (pretraitement == "SARIMA" && sortie == "cvs") stop("Sortie 'cvs' non prévue pour SARIMA")

  train <- df$date < date_split
  pp <- pretraiter_serie(df, train, periodes_ref, nettoyer_aberrants)
  s <- pp$s
  n_train <- sum(train)
  y_tr <- stats::ts(pp$y_log_propre[train], frequency = s)
  y_all <- stats::ts(pp$y_log_propre, frequency = s)
  saisonnier <- s > 1 && n_train >= 2 * s + 2

  out <- tryCatch({
    if (pretraitement == "SARIMA") {
      fit <- forecast::auto.arima(y_tr, seasonal = saisonnier, stepwise = TRUE, approximation = FALSE)
      pred_log <- as.numeric(stats::fitted(forecast::Arima(y_all, model = fit)))
      list(x = pp$y_log - pred_log, predits = exp(pred_log), cvs = vide,
           desc = forecast:::arima.string(fit))
    } else {
      # STL robuste sur l'apprentissage ; saison du test = dernier cycle appris
      if (saisonnier) {
        dec <- stats::stl(y_tr, s.window = "periodic", robust = TRUE)
        saison_tr <- as.numeric(dec$time.series[, "seasonal"])
        saison <- c(saison_tr, rep(tail(saison_tr, s), length.out = n - n_train))
      } else {
        saison <- rep(0, n)
      }
      cvs_log <- pp$y_log - saison
      if (sortie == "cvs") {
        list(x = cvs_log, predits = vide, cvs = exp(cvs_log),
             desc = if (saisonnier) "STL (saison periodique)" else "STL (pas de saison estimable)")
      } else {
        cvs_tr <- stats::ts(pp$y_log_propre[train] - saison[train], frequency = s)
        cvs_all <- stats::ts(pp$y_log_propre - saison, frequency = s)
        fit <- forecast::ets(cvs_tr, model = "ZZN", damped = NULL)
        ref <- forecast::ets(cvs_all, model = fit, use.initial.values = TRUE)
        pred_log <- as.numeric(stats::fitted(ref)) + saison
        list(x = pp$y_log - pred_log, predits = exp(pred_log), cvs = exp(cvs_log),
             desc = paste("STL +", fit$method))
      }
    }
  }, error = function(e) {
    warning(df$code_atc[1], " ", df$freq[1], " ", pretraitement, " : ", conditionMessage(e))
    NULL
  })
  out
}

#' Qualité du prétraitement : erreurs de prévision à un pas sur le test
#'
#' Indépendant des ruptures. Ne concerne que les sorties "residus" (qui ont une
#' prévision). Les périodes de référence (COVID) sont exclues.
#'
#' @param resultats Sortie de `run_grille_mp()`.
#' @return Par prétraitement × fréquence × ATC × découpage : MAPE, MdAPE, spécification.
erreurs_pretraitement <- function(resultats, periodes_ref = NULL) {
  resultats %>%
    filter(phase == "test", !is.na(predits), !is.na(observes)) %>%
    distinct(pretraitement, sortie_pretraitement, freq, code_atc, libelle, date_split, date,
             .keep_all = TRUE) %>%
    group_by(freq) %>%
    mutate(covid = .dans_periodes_ref(date, freq[1], periodes_ref)) %>%
    ungroup() %>%
    filter(!covid) %>%
    group_by(pretraitement, sortie_pretraitement, freq, code_atc, libelle, date_split) %>%
    summarise(
      n_test = n(),
      mape = 100 * mean(abs(observes - predits) / observes),
      mdape = 100 * median(abs(observes - predits) / observes),
      specification = first(specification),
      .groups = "drop"
    ) %>%
    arrange(freq, code_atc, mape)
}
