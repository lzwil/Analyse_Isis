######################## MV LOGISTIQUE : CC6 ###############################
library(MASS)   # stepAIC

# ---- Age en classes ----
data6 <- data6 %>%
  mutate(Age_Classe = cut(Age_An, breaks = c(-Inf, 6, Inf),
                          labels = c("<6", ">6"), right = FALSE))

# ---- Outcome CC6 en facteur binaire (la 2e modalité est l'événement modélisé) ----
table(data6$CC6, useNA = "ifany")   # vérifier le codage avant de continuer
data6$CC6 <- factor(data6$CC6)      # si 0/1 : levels 0 puis 1, OR pour CC6 = 1

# Variables imposées a priori
vars_forced <- c("I_Centre", "Age_Classe")

# Variables candidates ENVU
vars_envu <- c(
  "E_A_0CarnetdeSante", "E_B_0SuiviMed", "E_ToutesSecu150721",
  "E_D_Descol012019", "E_TousLogements150721", "E_ToutesASE150721",
  "E_H_ParentIsole", "E_O_InsecuAliment", "E_I_0Entourage",
  "C_IOTF3normal0", "E_M_Allophonie", "E_L_MobilitéRecente"
)

vars_analyse <- c(vars_forced, vars_envu, "CC6")

# Enlever NA
data_step <- data6 %>%
  dplyr::select(all_of(vars_analyse)) %>%
  filter(if_all(everything(), ~ !is.na(.)))
nrow(data_step)
table(data_step$CC6)

# ---- Modèles de base et complet ----
m_base <- glm(CC6 ~ I_Centre + Age_Classe,
              data = data_step, family = binomial)
summary(m_base)

m_complet <- glm(
  as.formula(paste("CC6 ~", paste(c(vars_forced, vars_envu), collapse = " + "))),
  data = data_step, family = binomial
)

scope_cc6 <- list(lower = formula(m_base), upper = formula(m_complet))
n_step <- nrow(data_step)

# ---- Sélection pas à pas ----
# AIC ascendant
m_AIC_up   <- stepAIC(m_base,    scope = scope_cc6, direction = "forward")
# AIC descendant
m_AIC_down <- stepAIC(m_complet, scope = scope_cc6, direction = "backward")
# BIC ascendant
m_BIC_up   <- stepAIC(m_base,    scope = scope_cc6, direction = "forward",
                      k = log(n_step))
# BIC descendant
m_BIC_down <- stepAIC(m_complet, scope = scope_cc6, direction = "backward",
                      k = log(n_step))

# ---- Comparaison des modèles ----
modeles <- list(
  "CC6 AIC ascendant"  = m_AIC_up,
  "CC6 AIC descendant" = m_AIC_down,
  "CC6 BIC ascendant"  = m_BIC_up,
  "CC6 BIC descendant" = m_BIC_down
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

# ---- Odds ratios du modèle retenu (exemple) ----
or_table <- function(m) {
  est <- cbind(OR = exp(coef(m)), exp(confint.default(m)))
  colnames(est) <- c("OR", "IC2.5", "IC97.5")
  round(cbind(est, p = summary(m)$coefficients[, 4]), 3)
}
or_table(m_BIC_down)
or_table(m_AIC_up)
or_table(m_AIC_down)


m84 <- glm(CC6 ~ I_Centre + Age_Classe + M_cl6.26param84,
         data = data6, family = binomial)
summary(m84)
or_table(m84)
