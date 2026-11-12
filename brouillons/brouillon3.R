######################## MV LOGISTIQUE : C_IndiceCO, enfants < 6 ans ###############################
library(MASS)   # stepAIC

# ---- Restriction aux moins de 6 ans ----
data_u6 <- data6 %>% filter(Age_An < 6)
nrow(data_u6)
summary(data_u6$Age_An)

# ---- Outcome binaire : indice CO > 0 (l'événement modélisé est "Oui") ----
summary(data_u6$CC6)
data_u6$CO_bin <- factor(as.integer(data_u6$C_IndiceCO > 0),
                         levels = c(0, 1), labels = c("Non", "Oui"))
table(data_u6$CO_bin, useNA = "ifany")

# Variables imposées a priori
vars_forced <- c("I_Centre")

# Variables candidates ENVU
vars_envu <- c(
  "E_A_0CarnetdeSante", "E_B_0SuiviMed", "E_ToutesSecu150721",
  "E_D_Descol012019", "E_TousLogements150721", "E_ToutesASE150721",
  "E_H_ParentIsole", "E_O_InsecuAliment", "E_I_0Entourage",
  "C_IOTF3normal0", "E_M_Allophonie", "E_L_MobilitéRecente"
)

vars_analyse <- c(vars_forced, vars_envu, "CO_bin")

# Enlever NA
data_step <- data_u6 %>%
  dplyr::select(all_of(vars_analyse)) %>%
  filter(if_all(everything(), ~ !is.na(.)))
nrow(data_step)
table(data_step$CO_bin)

# Vérifier qu'aucune variable n'a une seule modalité après filtrage
sapply(data_step[vars_analyse], function(x) length(unique(x)))

# ---- Modèles de base et complet ----
m_base <- glm(CC6 ~ I_Centre,
              data = data_step, family = binomial)
summary(m_base)

m_complet <- glm(
  as.formula(paste("CC6 ~", paste(c(vars_forced, vars_envu), collapse = " + "))),
  data = data_step, family = binomial
)

scope_co <- list(lower = formula(m_base), upper = formula(m_complet))
n_step <- nrow(data_step)

# ---- Sélection pas à pas ----
# AIC ascendant
m_AIC_up   <- stepAIC(m_base,    scope = scope_co, direction = "forward")
# AIC descendant
m_AIC_down <- stepAIC(m_complet, scope = scope_co, direction = "backward")
# BIC ascendant
m_BIC_up   <- stepAIC(m_base,    scope = scope_co, direction = "forward",
                      k = log(n_step))
# BIC descendant
m_BIC_down <- stepAIC(m_complet, scope = scope_co, direction = "backward",
                      k = log(n_step))

# ---- Comparaison des modèles ----
modeles <- list(
  "CO AIC ascendant"  = m_AIC_up,
  "CO AIC descendant" = m_AIC_down,
  "CO BIC ascendant"  = m_BIC_up,
  "CO BIC descendant" = m_BIC_down
)

comparaison <- data.frame(
  modele = names(modeles),
  AIC = sapply(modeles, AIC),
  BIC = sapply(modeles, BIC),
  n   = sapply(modeles, nobs),
  variables = sapply(modeles, function(m)
    paste(attr(terms(m), "term.labels"), collapse = " + ")),
  row.names = NULL
)
comparaison

# ---- Odds ratios des modèles retenus ----
or_table <- function(m) {
  est <- cbind(OR = exp(coef(m)), exp(confint.default(m)))
  colnames(est) <- c("OR", "IC2.5", "IC97.5")
  round(cbind(est, p = summary(m)$coefficients[, 4]), 3)
}
or_table(m_BIC_down)
or_table(m_AIC_up)
or_table(m_AIC_down)

summary(m_AIC_up)
