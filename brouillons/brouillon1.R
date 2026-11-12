######################## MV ###############################

# ---- Age en classes ----
# right = FALSE : intervalles [a, b[ -> <6 = [-Inf,6[, 6-11 = [6,12[, >=12 = [12,Inf[
data6 <- data6 %>%
  mutate(Age_Classe = cut(Age_An, breaks = c(-Inf, 6, Inf),
                          labels = c("<6", ">6"),
                          right = FALSE))
table(data6$Age_Classe, useNA = "ifany")   # vérifier les effectifs

# Variables imposées a priori
vars_forced <- c("I_Centre", "Age_Classe")

# Variables candidates ENVU
vars_envu <- c(
  "E_A_0CarnetdeSante",
  "E_B_0SuiviMed",
  "E_ToutesSecu150721",
  "E_D_Descol012019",
  "E_TousLogements150721",
  "E_ToutesASE150721",
  "E_H_ParentIsole",
  "E_O_InsecuAliment",
  "E_I_0Entourage",
  "C_IOTF3normal0",
  "E_M_Allophonie",
  "E_L_MobilitéRecente"
)

vars_analyse <- c(
  vars_forced,
  vars_envu,
  "C_Nbcaries",
  "C_IndiceCO"
)

# Enlever NA
data_step <- data6 %>%
  dplyr::select(all_of(vars_analyse)) %>%
  filter(if_all(everything(), ~ !is.na(.)))
nrow(data_step)

# MODELE CARIES

# Modèle de base : centre et âge (en classes)
m_caries_base <- glm.nb(
  C_Nbcaries ~ I_Centre + Age_Classe,
  data = data_step
)
summary(m_caries_base)

# Modèle complet
m_caries_complet <- glm.nb(
  C_Nbcaries ~ I_Centre + Age_Classe +
    E_A_0CarnetdeSante +
    E_B_0SuiviMed +
    E_ToutesSecu150721 +
    E_D_Descol012019 +
    E_TousLogements150721 +
    E_ToutesASE150721 +
    E_H_ParentIsole +
    E_O_InsecuAliment +
    E_I_0Entourage +
    C_IOTF3normal0 +
    E_M_Allophonie +
    E_L_MobilitéRecente,
  data = data_step
)

# AIC et BIC sont des critères de comparaison de modèles 
# il cherchent un compromis entre la qualité de l'ajustement (est ce que le modèle explique bien les données observées)
# et la complexité du modèle (un modèle avec trop de variables devient inutilement complexe)
# AIC ascendant. On rajoute une a une les variables envu
# stepAIC s'arrete quand aucun changement de variable (rajout ou suppression) n'améliore l'AIC.
m_caries_AIC_up <- stepAIC(
  m_caries_base,
  scope = list(
    lower = formula(m_caries_base),
    upper = formula(m_caries_complet)
  ),
  direction = "forward"
)

# AIC descendant
m_caries_AIC_down <- stepAIC(
  m_caries_complet,
  scope = list(
    lower = formula(m_caries_base),
    upper = formula(m_caries_complet)
  ),
  direction = "backward"
)

# BIC ascendant
m_caries_BIC_up <- stepAIC(
  m_caries_base,
  scope = list(
    lower = formula(m_caries_base),
    upper = formula(m_caries_complet)
  ),
  direction = "forward",
  k = log(nrow(data_step))
)

# BIC descendant
m_caries_BIC_down <- stepAIC(
  m_caries_complet,
  scope = list(
    lower = formula(m_caries_base),
    upper = formula(m_caries_complet)
  ),
  direction = "backward",
  k = log(nrow(data_step))
)

# ---- 4. MODELE INDICE CO ----

# Modèle de base : centre et âge (en classes)
m_co_base <- glm.nb(
  C_IndiceCO ~ I_Centre + Age_Classe,
  data = data_step
)

# Modèle complet
m_co_complet <- glm.nb(
  C_IndiceCO ~ I_Centre + Age_Classe +
    E_A_0CarnetdeSante +
    E_B_0SuiviMed +
    E_ToutesSecu150721 +
    E_D_Descol012019 +
    E_TousLogements150721 +
    E_ToutesASE150721 +
    E_H_ParentIsole +
    E_O_InsecuAliment +
    E_I_0Entourage +
    C_IOTF3normal0 +
    E_M_Allophonie +
    E_L_MobilitéRecente,
  data = data_step
)

# AIC ascendant
m_co_AIC_up <- stepAIC(
  m_co_base,
  scope = list(
    lower = formula(m_co_base),
    upper = formula(m_co_complet)
  ),
  direction = "forward"
)

# AIC descendant
m_co_AIC_down <- stepAIC(
  m_co_complet,
  scope = list(
    lower = formula(m_co_base),
    upper = formula(m_co_complet)
  ),
  direction = "backward"
)

# BIC ascendant
m_co_BIC_up <- stepAIC(
  m_co_base,
  scope = list(
    lower = formula(m_co_base),
    upper = formula(m_co_complet)
  ),
  direction = "forward",
  k = log(nrow(data_step))
)

# BIC descendant
m_co_BIC_down <- stepAIC(
  m_co_complet,
  scope = list(
    lower = formula(m_co_base),
    upper = formula(m_co_complet)
  ),
  direction = "backward",
  k = log(nrow(data_step))
)

# ---- 5. COMPARAISON DES MODELES ----

comparaison <- data.frame(
  modele = c(
    "Caries AIC ascendant",
    "Caries AIC descendant",
    "Caries BIC ascendant",
    "Caries BIC descendant",
    "CO AIC ascendant",
    "CO AIC descendant",
    "CO BIC ascendant",
    "CO BIC descendant"
  ),
  AIC = c(
    AIC(m_caries_AIC_up),
    AIC(m_caries_AIC_down),
    AIC(m_caries_BIC_up),
    AIC(m_caries_BIC_down),
    AIC(m_co_AIC_up),
    AIC(m_co_AIC_down),
    AIC(m_co_BIC_up),
    AIC(m_co_BIC_down)
  ),
  BIC = c(
    BIC(m_caries_AIC_up),
    BIC(m_caries_AIC_down),
    BIC(m_caries_BIC_up),
    BIC(m_caries_BIC_down),
    BIC(m_co_AIC_up),
    BIC(m_co_AIC_down),
    BIC(m_co_BIC_up),
    BIC(m_co_BIC_down)
  ),
  n = c(
    nobs(m_caries_AIC_up),
    nobs(m_caries_AIC_down),
    nobs(m_caries_BIC_up),
    nobs(m_caries_BIC_down),
    nobs(m_co_AIC_up),
    nobs(m_co_AIC_down),
    nobs(m_co_BIC_up),
    nobs(m_co_BIC_down)
  )
)

comparaison
summary(m_co_complet)


summary(m_caries_AIC_up)
summary(m_caries_AIC_down)
summary(m_caries_BIC_up)
summary(m_caries_BIC_down)
summary(m_co_AIC_up)
summary(m_co_AIC_down)
summary(m_co_BIC_up)
summary(m_co_BIC_down)



#caries
m_caries_param84 <- glm.nb(
  C_Nbcaries ~ I_Centre + Age_Classe +
    M_cl6.26param84,
  data = data6
)

# C_IndiceCO
m_caries_param84CO <- glm.nb(
  C_IndiceCO ~ I_Centre + Age_Classe +
    M_cl6.26param84,
  data = data6
)

data_step$M_cl6.26param84
summary(m_caries_param84)
summary(m_caries_param84CO)

########## logistique ##########
m <- glm(CC6 ~ I_Centre + Age_Classe + E_A_0CarnetdeSante,
         data = data6, family = binomial)
summary(m)

