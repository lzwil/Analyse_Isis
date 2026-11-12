library(openxlsx)
library(MASS)

# ---- Fonction : modèle -> tableau de résultats ----
tableau_nb <- function(modele, ic = c("profil", "wald")) {
  ic <- match.arg(ic)
  
  coefs <- summary(modele)$coefficients
  
  ci <- if (ic == "profil") {
    suppressMessages(confint(modele))          # IC par vraisemblance profilée
  } else {
    confint.default(modele)                    # IC de Wald (plus rapide)
  }
  
  res <- data.frame(
    Variable   = rownames(coefs),
    Coef       = coefs[, "Estimate"],
    IRR        = exp(coefs[, "Estimate"]),
    IC_inf     = exp(ci[rownames(coefs), 1]),
    IC_sup     = exp(ci[rownames(coefs), 2]),
    p_value    = coefs[, "Pr(>|z|)"],
    row.names  = NULL
  )
  
  # Conventions de format : IRR/IC à 2 décimales, p à 3 chiffres significatifs
  res$Coef    <- round(res$Coef, 3)
  res$IRR     <- round(res$IRR, 2)
  res$IC_inf  <- round(res$IC_inf, 2)
  res$IC_sup  <- round(res$IC_sup, 2)
  res$p_value <- signif(res$p_value, 3)
  
  res
}

# ---- Fonction : statistiques globales du modèle ----
stats_nb <- function(modele) {
  data.frame(
    Indicateur = c("Formule", "n", "AIC", "BIC", "logLik", "theta", "SE theta"),
    Valeur = c(
      paste(deparse(formula(modele)), collapse = ""),
      nobs(modele),
      round(AIC(modele), 2),
      round(BIC(modele), 2),
      round(as.numeric(logLik(modele)), 2),
      round(modele$theta, 3),
      round(modele$SE.theta, 3)
    )
  )
}

# ---- Export d'un modèle ----
export_modele_excel <- function(modele, fichier, nom_feuille = "Modele") {
  wb <- createWorkbook()
  
  entete <- createStyle(textDecoration = "bold", fgFill = "#D9E1F2",
                        border = "bottom", halign = "center")
  signif_style <- createStyle(fgFill = "#E2EFDA")   # lignes p < 0.05
  
  # Feuille 1 : coefficients
  res <- tableau_nb(modele)
  addWorksheet(wb, nom_feuille)
  writeData(wb, nom_feuille, res, headerStyle = entete)
  setColWidths(wb, nom_feuille, cols = 1:ncol(res), widths = c(40, 10, 10, 10, 10, 10))
  
  # Surligner les lignes significatives (hors intercept)
  lignes_sig <- which(res$p_value < 0.05 & res$Variable != "(Intercept)") + 1
  if (length(lignes_sig) > 0) {
    addStyle(wb, nom_feuille, signif_style, rows = lignes_sig,
             cols = 1:ncol(res), gridExpand = TRUE, stack = TRUE)
  }
  
  # Feuille 2 : statistiques du modèle
  addWorksheet(wb, "Stats_modele")
  writeData(wb, "Stats_modele", stats_nb(modele), headerStyle = entete)
  setColWidths(wb, "Stats_modele", cols = 1:2, widths = c(15, 70))
  
  saveWorkbook(wb, fichier, overwrite = TRUE)
  invisible(res)
}



modeles <- list(
  Caries_AIC_up   = m_caries_AIC_up,
  Caries_AIC_down = m_caries_AIC_down,
  Caries_BIC_up   = m_caries_BIC_up,
  Caries_BIC_down = m_caries_BIC_down,
  CO_AIC_up       = m_co_AIC_up,
  CO_AIC_down     = m_co_AIC_down,
  CO_BIC_up       = m_co_BIC_up,
  CO_BIC_down     = m_co_BIC_down
)

wb <- createWorkbook()
entete <- createStyle(textDecoration = "bold", fgFill = "#D9E1F2", border = "bottom")

for (nom in names(modeles)) {
  addWorksheet(wb, nom)
  writeData(wb, nom, tableau_nb(modeles[[nom]]), headerStyle = entete)
  # stats du modèle sous le tableau
  writeData(wb, nom, stats_nb(modeles[[nom]]), startRow = nrow(tableau_nb(modeles[[nom]])) + 4,
            headerStyle = entete)
  setColWidths(wb, nom, cols = 1:6, widths = c(40, 10, 10, 10, 10, 10))
}

# Feuille de comparaison AIC/BIC
addWorksheet(wb, "Comparaison")
writeData(wb, "Comparaison", comparaison, headerStyle = entete)

saveWorkbook(wb, "modeles_NB_caries_CO.xlsx", overwrite = TRUE)