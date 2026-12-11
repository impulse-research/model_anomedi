# =============================================================================
# Modèles de prévision désaisonnalisés : SARIMA, ARIMAX, STL + ETS, naïf saisonnier
# =============================================================================
#
# Principe : une alerte = valeur observée sous la borne basse de la PRÉVISION À
# UN PAS. Les paramètres sont estimés sur l'apprentissage seul, puis le modèle est
# appliqué tel quel à toute la série (forecast::Arima(model = ), ets(model = )) :
# chaque prévision de test n'utilise que les valeurs passées, sans réestimation.
#
# Prétraitement commun (pretraiter_serie) :
# - passage au log (effets saisonniers multiplicatifs -> additifs) ;
# - périodes de référence (COVID) : neutralisées dans l'apprentissage, soit par
#   interpolation (SARIMA, STL + ETS, naïf), soit par une indicatrice (ARIMAX) ;
# - valeurs aberrantes de l'apprentissage remplacées (forecast::tsclean), option.
#
# Désaisonnalisation STL : la STL est estimée sur l'apprentissage seulement ; la
# composante saisonnière du test est celle du dernier cycle de l'apprentissage
# (pas de fuite d'information du test vers le modèle).
#
# Signaux, au format commun :
# - score = écart standardisé changé de signe : (log prévu - log observé) / sigma,
#   sigma = écart-type robuste (MAD) des résidus à un pas de l'apprentissage hors COVID ;
# - anomalie_basse = observé < ic_inf (score > seuil = quantile normal du niveau) ;
# - signal_persistant = au moins n_persistance anomalies consécutives ;
# - alerte_cusum = CUSUM bas sur les écarts standardisés (k, h), sensible aux
#   baisses modérées mais durables qu'un seuil point par point rate.
#
# Dépendance : forecast (Arima, auto.arima, ets, mstl/stl, na.interp, tsclean).

.periodicite <- function(freq) c(mois = 12L, trimestre = 4L, semestre = 2L, annee = 1L)[[freq]]

# Indicatrice : la période [date, date + pas[ chevauche une période de référence
.dans_periodes_ref <- function(dates, freq, periodes_ref) {
  if (is.null(periodes_ref) || nrow(periodes_ref) == 0) return(rep(FALSE, length(dates)))
  fin <- as.Date(vapply(dates, function(d) seq(d, by = .pas_freq(freq), length.out = 2)[2], numeric(1)),
                 origin = "1970-01-01") - 1
  vapply(seq_along(dates), function(k) any(dates[k] <= periodes_ref$Fin & fin[k] >= periodes_ref$Debut), logical(1))
}

#' Prétraitement d'une série (un ATC)
#'
#' @param df Série d'un ATC (`date`, `valeur`), triée.
#' @param train Indicatrice logique de l'apprentissage.
#' @param periodes_ref Sortie de `get_periodes_reference()`.
#' @param nettoyer_aberrants Remplace les valeurs aberrantes de l'apprentissage (`tsclean`).
#' @return list(y_log, y_log_propre, covid, s) : log brut, log prétraité (apprentissage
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

# CUSUM bas sur des écarts standardisés z (z < 0 = sous la prévision)
.cusum_bas <- function(z, k = 0.5, h = 4) {
  S <- numeric(length(z)); prec <- 0
  for (t in seq_along(z)) {
    prec <- if (is.na(z[t])) prec else max(0, prec - z[t] - k)
    S[t] <- prec
  }
  S > h
}

# Prévisions à un pas (échelle log) d'une variante, paramètres estimés sur l'apprentissage
.prevoir_un_pas <- function(variante, pp, train) {
  s <- pp$s
  n_train <- sum(train)
  y_tr <- stats::ts(pp$y_log_propre[train], frequency = s)
  y_all <- stats::ts(pp$y_log_propre, frequency = s)
  saisonnier <- s > 1 && n_train >= 2 * s + 2

  switch(variante,
    "Naif saisonnier" = {
      lag <- if (saisonnier) s else 1
      c(rep(NA, lag), head(pp$y_log_propre, -lag))
    },
    "SARIMA" = {
      fit <- forecast::auto.arima(y_tr, seasonal = saisonnier, stepwise = TRUE, approximation = FALSE)
      list(pred = as.numeric(stats::fitted(forecast::Arima(y_all, model = fit))), desc = forecast:::arima.string(fit))
    },
    "ARIMAX" = {
      # log brut (COVID non interpolé) + indicatrice COVID en régresseur
      y_tr_brut <- stats::ts(forecast::na.interp(stats::ts(pp$y_log[train], frequency = s)), frequency = s)
      y_all_brut <- stats::ts(as.numeric(forecast::na.interp(stats::ts(pp$y_log, frequency = s))), frequency = s)
      x_all <- matrix(as.numeric(pp$covid), ncol = 1, dimnames = list(NULL, "covid"))
      if (length(unique(x_all[train, 1])) < 2) {
        # pas de COVID dans l'apprentissage : régresseur inestimable -> SARIMA sur log brut
        fit <- forecast::auto.arima(y_tr_brut, seasonal = saisonnier, stepwise = TRUE, approximation = FALSE)
        return(list(pred = as.numeric(stats::fitted(forecast::Arima(y_all_brut, model = fit))),
                    desc = paste(forecast:::arima.string(fit), "(sans régresseur)")))
      }
      fit <- forecast::auto.arima(y_tr_brut, xreg = x_all[train, , drop = FALSE], seasonal = saisonnier,
                                  stepwise = TRUE, approximation = FALSE)
      # en test, l'effet COVID n'est pas ajouté : la référence est la demande « normale »
      x_pred <- x_all; x_pred[!train, ] <- 0
      list(pred = as.numeric(stats::fitted(forecast::Arima(y_all_brut, model = fit, xreg = x_pred))),
           desc = forecast:::arima.string(fit))
    },
    "STL + ETS" = {
      if (saisonnier) {
        dec <- stats::stl(y_tr, s.window = "periodic", robust = TRUE)
        saison_tr <- as.numeric(dec$time.series[, "seasonal"])
        dernier_cycle <- tail(saison_tr, s)
        n_te <- length(pp$y_log_propre) - n_train
        saison <- c(saison_tr, rep(dernier_cycle, length.out = n_te))
      } else {
        saison <- rep(0, length(pp$y_log_propre))
      }
      cvs_tr <- stats::ts(pp$y_log_propre[train] - saison[train], frequency = s)
      cvs_all <- stats::ts(pp$y_log_propre - saison, frequency = s)
      fit <- forecast::ets(cvs_tr, model = "ZZN", damped = NULL)
      ref <- forecast::ets(cvs_all, model = fit, use.initial.values = TRUE)
      list(pred = as.numeric(stats::fitted(ref)) + saison, desc = fit$method)
    },
    stop("Variante inconnue : ", variante)
  )
}

#' Un modèle de prévision pour un ATC
#'
#' @param df Série d'un ATC (`read_series()`).
#' @param date_split Première date de test.
#' @param variante `"SARIMA"`, `"ARIMAX"`, `"STL + ETS"` ou `"Naif saisonnier"`.
#' @param niveau Niveau de l'intervalle de prévision (bilatéral).
#' @param n_persistance Anomalies consécutives pour `signal_persistant`.
#' @param cusum_k,cusum_h Paramètres du CUSUM bas (en écarts-types).
#' @return Résultats au format commun (+ `alerte_cusum`, `specification`).
prevision_atc <- function(df, date_split, variante, periodes_ref = NULL, niveau = 0.95,
                          n_persistance = 2, cusum_k = 0.5, cusum_h = 4, nettoyer_aberrants = TRUE) {
  df <- df %>% arrange(date)
  train <- df$date < date_split
  pp <- pretraiter_serie(df, train, periodes_ref, nettoyer_aberrants)

  out <- tryCatch(.prevoir_un_pas(variante, pp, train),
                  error = function(e) { warning(df$code_atc[1], " ", variante, " : ", conditionMessage(e)); NULL })
  if (is.null(out)) return(tibble())
  if (!is.list(out)) out <- list(pred = out, desc = variante)
  pred_log <- out$pred

  # Dispersion : MAD des résidus à un pas de l'apprentissage, hors périodes de référence
  res_tr <- (pp$y_log - pred_log)[train & !pp$covid]
  sigma <- stats::mad(res_tr, na.rm = TRUE)
  if (!is.finite(sigma) || sigma == 0) sigma <- stats::sd(res_tr, na.rm = TRUE)
  zc <- stats::qnorm(1 - (1 - niveau) / 2)

  z <- (pp$y_log - pred_log) / sigma
  anomalie <- !train & coalesce(z < -zc, FALSE)
  cusum <- .cusum_bas(ifelse(train, NA, z), cusum_k, cusum_h)

  df %>%
    transmute(
      code_atc, libelle, freq, date, periode,
      phase = if_else(train, "apprentissage", "test"),
      observes = valeur,
      predits = exp(pred_log),
      ic_inf = exp(pred_log - zc * sigma),
      ic_sup = exp(pred_log + zc * sigma),
      score = -z, seuil = zc,
      sens = case_when(is.na(z) ~ NA_character_, z < 0 ~ "basse", TRUE ~ "haute"),
      anomalie_basse = anomalie,
      signal_persistant = .persistant(anomalie, n_persistance),
      alerte_cusum = cusum & !train,
      specification = out$desc
    )
}

#' Lance les modèles de prévision sur tous les ATC et fréquences
#'
#' @param series Liste nommée par fréquence de sorties de `read_series()`.
#' @param ruptures Sortie de `read_ruptures()` (sert au découpage `"premiere_rupture"`).
#' @param variantes Modèles à lancer.
#' @param n_persistance Vecteur nommé par fréquence.
#' @return Résultats au format commun, toutes variantes empilées.
run_grille_prevision <- function(series, ruptures, periodes_ref = NULL,
                                 variantes = c("Naif saisonnier", "SARIMA", "ARIMAX", "STL + ETS"),
                                 niveau = 0.95,
                                 n_persistance = c(mois = 3, trimestre = 2, semestre = 2),
                                 cusum_k = 0.5, cusum_h = 4, nettoyer_aberrants = TRUE,
                                 split = "premiere_rupture", date_defaut = "2022-01-01",
                                 min_train_annees = 3) {
  journal_split <- list()
  res <- imap_dfr(series, function(s, freq) {
    s %>% group_split(code_atc) %>% map_dfr(function(df) {
      atc <- df$code_atc[1]
      r_atc <- ruptures %>% filter(code_atc == atc)
      sp <- choisir_split(df$date, r_atc, split, date_defaut, min_train_annees,
                          min_points = 2 * .periodicite(freq) + 2)
      journal_split[[length(journal_split) + 1]] <<- tibble(freq = freq, code_atc = atc,
                                                            date_split = sp$date_split, split_source = sp$source)
      if (is.na(sp$date_split)) return(tibble())
      map_dfr(variantes, function(v) {
        prevision_atc(df, sp$date_split, v, periodes_ref, niveau,
                      n_persistance = n_persistance[[freq]] %||% 2,
                      cusum_k = cusum_k, cusum_h = cusum_h, nettoyer_aberrants = nettoyer_aberrants) %>%
          mutate(modele = v, variante = v, date_split = sp$date_split, split_source = sp$source,
                 n_ruptures_apprentissage = sum(r_atc$date_debut_rupture < sp$date_split))
      })
    })
  })
  attr(res, "splits") <- bind_rows(journal_split)
  res %>% relocate(modele, variante, freq, code_atc, libelle, date, periode, phase)
}

#' Erreurs de prévision à un pas sur le test (indépendantes des ruptures)
#'
#' Utile sans fichier de ruptures : un bon modèle d'alerte doit d'abord bien prévoir
#' la demande normale. Les périodes de référence (COVID) sont exclues.
#'
#' @return Par variante × fréquence × ATC : MAPE, MdAPE, couverture de l'intervalle,
#'   part des périodes sous la borne basse.
erreurs_prevision <- function(resultats, periodes_ref = NULL) {
  resultats %>%
    filter(phase == "test", !is.na(predits), !is.na(observes)) %>%
    group_by(freq) %>%
    mutate(covid = .dans_periodes_ref(date, freq[1], periodes_ref)) %>%
    ungroup() %>%
    filter(!covid) %>%
    group_by(variante, freq, code_atc, libelle) %>%
    summarise(
      n_test = n(),
      mape = 100 * mean(abs(observes - predits) / observes),
      mdape = 100 * median(abs(observes - predits) / observes),
      couverture_ic = mean(observes >= ic_inf & observes <= ic_sup),
      part_sous_ic = mean(observes < ic_inf),
      specification = first(specification),
      .groups = "drop"
    ) %>%
    arrange(freq, code_atc, mape)
}
