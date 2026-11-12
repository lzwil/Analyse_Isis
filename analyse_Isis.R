library(dplyr)
library(openxlsx)
library(MASS)
library(ggplot2)
library(car)
library(FactoMineR)
library(factoextra)
library(missMDA)
library(GPArotation)
library(explor)
library(ggrepel)
library(ade4)
library(haven)

setwd("C:\\Users\\leozw\\Desktop\\these_Isis")

# Lire fichier SPSS 
dataSAV <- read_sav("ENVURG DATA 03.09.26.sav")

# Variables à extraire
vars_SAV <- c(
  "I_Centre", "I_IPPIsisDents", "IOTF4Normal0", "IOTF3Normal0", "I_Code_patient",
  "I_CodeCentre211221", "I_Sexe", "Age_An", "Age_AnPl", "Cl_Age_An",
  "I_DdN", "gender", "C_IOTF3normal0", "C_Asthme270122", "C_Nbdents",
  "C_Nbcaries", "C_Nbcariestraitées", "C_Poidsdenaissancekg", "C_PetitPoidsdeNaissance", "C_Terme",
  "C_Prematurite", "C_NbPassSaup365derniersJ", "C_RetardRou100621", "C_RetardTET100621", "E_A_0CarnetdeSante",
  "E_B_0SuiviMed", "E_ToutesSecu150721", "E_dC_Secu1", "E_dC_Secu2", "E_dC_Secu3",
  "E_dC_Secu45", "E_D_Descol012019", "E_TousLogements150721", "E_dE_Logement1", "E_dE_Logement2",
  "E_dE_Logement3", "E_ToutesASE150721", "E_dG_TravSoc1", "E_dG_TravSoc2", "E_H_ParentIsole",
  "E_O_InsecuAliment", "E_I_0Entourage", "E_M_Allophonie", "M_param84", "M_cl6.26param84",
  "LigneIsis", "Ligne", "IRIS", "APL17CC", "FDep15IRIS",
  "FDep15IRISquintile", "FDep15CC", "FDep15CCquintile", "EDI17IRIS", "EDI17IRISquintile",
  "EDI17CC", "EDI17CCquintile", "IOTF3_Nl0", "C_IndiceCO", "CC6",
  "E_L_MobilitéRecente"
)

# Extraction des variables
dataSAV <- dataSAV[, vars_SAV]


# Remettre les noms de modalités AVANT de filtrer
dataSAV <- dataSAV %>%
  mutate(across(
    c(E_ToutesSecu150721, E_TousLogements150721,
      M_cl6.26param84, E_ToutesASE150721),
    as_factor
  ))


############ A PARTIR DE LA ON UTILISE dataSAV #############

# Combien d'enfants par classe d'âge avec IPPIsisDents
count(dataSAV, Age_An >= 6, I_IPPIsisDents == 1)

# Filtrer les enfants sur IPPIsisDents (tous âges) + classe d'âge
data_age <- dataSAV %>%
  filter(I_IPPIsisDents == 1) %>%
  mutate(Age_Classe = cut(Age_An, breaks = c(-Inf, 6, Inf),
                          labels = c("<6", ">=6"), right = FALSE))
table(data_age$Age_Classe, useNA = "ifany")

# Triage variables factorielles et numériques
fac <- c("I_Centre", "gender", "E_A_0CarnetdeSante", "E_B_0SuiviMed",
         "E_ToutesSecu150721", "E_D_Descol012019", "E_TousLogements150721",
         "E_ToutesASE150721", "E_H_ParentIsole", "E_O_InsecuAliment",
         "E_I_0Entourage", "E_M_Allophonie", "M_cl6.26param84",
         "FDep15IRISquintile", "C_IOTF3normal0", "E_L_MobilitéRecente")
num <- c("Age_An", "M_param84", "FDep15IRIS", "APL17CC", "C_NbPassSaup365derniersJ")

# Facteurs (libellés SPSS) + CC6 en facteur binaire
data_age <- data_age %>%
  mutate(across(all_of(c(fac, "CC6")), haven::as_factor))
table(data_age$CC6, useNA = "ifany")   # vérifier le codage (l'événement = 2e modalité)

# Prendre les bonnes classes de référence
data_age <- data_age %>% mutate(
  E_ToutesSecu150721    = relevel(E_ToutesSecu150721, ref = "PUMA+Mutuelle"),
  E_TousLogements150721 = relevel(E_TousLogements150721, ref = "Logement personnel et salubre"),
  M_cl6.26param84       = relevel(M_cl6.26param84, ref = "No deprivation"),
  E_ToutesASE150721     = relevel(E_ToutesASE150721, ref = "pas de besoin de suivi social"))

# Fonction univariée : BN (IRR) ou logistique (OR) selon la famille
# - BN : theta fixé, dispersion = 1 (comme avant)
# - logistique : binomial, estimation = OR
uni_glm <- function(y, x, data, type = c("nb", "logit"), theta = 1) {
  type <- match.arg(type)
  fam  <- if (type == "nb") negative.binomial(theta) else binomial()
  m    <- glm(reformulate(x, y), family = fam, data = data)
  b    <- coef(m)
  se   <- sqrt(diag(vcov(m, dispersion = 1)))
  
  terme <- substring(names(b), nchar(x) + 1)
  terme[terme == ""] <- "(continue)"
  
  data.frame(outcome = y, modele = type, variable = x, terme = terme, n = nobs(m),
             estimation = exp(b), IC_bas = exp(b - 1.96 * se), IC_haut = exp(b + 1.96 * se),
             p = 2 * pnorm(-abs(b / se)), row.names = NULL)[-1, ]
}

# Outcomes, type de modèle et nom court pour les onglets
outcomes <- list(
  list(y = "C_Nbcaries", type = "nb",    nom = "C_BINOM"),
  list(y = "C_IndiceCO", type = "nb",    nom = "CO_BINOM"),
  list(y = "CC6",        type = "logit", nom = "CC6_logistique")
)

# Noms de strates pour les onglets (pas de < ou > dans un nom d'onglet)
nom_strate <- c("<6" = "moins6ans", ">=6" = "6ans_et_plus")

# Un tableau par strate d'âge x outcome, nommé explicitement
tableaux <- list()
for (cl in levels(data_age$Age_Classe)) {
  d <- data_age %>% filter(Age_Classe == cl) %>% droplevels()
  for (o in outcomes) {
    tab <- do.call(rbind, lapply(c(fac, num), function(x)
      tryCatch(uni_glm(o$y, x, d, o$type), error = function(e) NULL)))
    tab[, c("estimation", "IC_bas", "IC_haut")] <-
      round(tab[, c("estimation", "IC_bas", "IC_haut")], 2)
    tab$p <- signif(tab$p, 3)
    # Renommer la colonne selon le modèle : IRR (BN) ou OR (logistique)
    names(tab)[names(tab) == "estimation"] <- if (o$type == "nb") "IRR" else "OR"
    tableaux[[paste(o$nom, nom_strate[[cl]], sep = "_")]] <- tab
  }
}

names(tableaux)   # vérifier les noms d'onglets
write.xlsx(tableaux, "glm_univaries_par_age.xlsx")


################################### ACM ########################################

# ---- 1. Jeu de données (noms de variables d'origine) ----
vars_act <- c("E_A_0CarnetdeSante", "E_B_0SuiviMed", "E_ToutesSecu150721",
              "E_D_Descol012019", "E_TousLogements150721", "E_ToutesASE150721",
              "E_H_ParentIsole", "E_O_InsecuAliment", "E_I_0Entourage",
              "C_IOTF3normal0", "C_Nbcaries", "C_IndiceCO", "C_NbPassSaup365derniersJ", "E_L_MobilitéRecente",
              "M_cl6.26param84")
vars_sup <- c("C_Nbcaries", "C_IndiceCO")   # variables indicatives

# Regrouper les indices caries et CO en classes
acm_df <- dataSAV %>%
  dplyr::select(all_of(c(vars_act))) %>%
  mutate(
    C_Nbcaries = cut(C_Nbcaries, c(-Inf, 0, 1, 2, Inf),
                     labels = c("0", "1", "2", ">=3")),
    C_IndiceCO = cut(C_IndiceCO, c(-Inf, 0, 1, 2, 4, Inf),
                     labels = c("0", "1", "2", "3-4", ">=5")),
    C_NbPassSaup365derniersJ = cut(C_NbPassSaup365derniersJ, c(-Inf, 0, 1, 2, 3, Inf),
                                   labels = c("0", "1", "2", "3", ">=4"))
  )

# Tout en facteur, modalités préfixées par le nom de la variable (NA conservés)
for (v in names(acm_df)) {
  f <- droplevels(haven::as_factor(acm_df[[v]]))
  levels(f) <- paste0(v, "_", levels(f))
  acm_df[[v]] <- f
}
summary(acm_df)   # vérifier les effectifs de chaque modalité


# ---- 2. ACM ----
res <- MCA(acm_df, ncp = 50, quali.sup = which(names(acm_df) %in% vars_sup),
           graph = FALSE)
#explor(res)

# ---- 3. Valeurs propres ----
res$eig # Regarder la distribution des eigenvalue et leur pourcentage
res$var$coord
fviz_screeplot(res, addlabels = TRUE, ncp = 5)


# ---- 4. Plans 1/2, 2/3, 1/3 (non tournés) ----
# fviz_mca_var trace un nuage où chaque pointe est une modalité
# on prend les 15 les plus contributives
# plus un point est éloigné, plus la modalité est atypique par rapport à l’ensemble des enfants.
# couleur: contribution à la construction des deux axes affichés

for (ax in list(c(1,2), c(2,3), c(1,3))) {
  p <- fviz_mca_var(res, axes = ax, repel = TRUE, col.var = "contrib",
                    gradient.cols = c("grey60", "orange", "red"),
                    select.var = list(contrib = 25))
  # Variables supplémentaires en bleu
  p <- fviz_add(p, res$quali.sup$coord[, ax], color = "blue",
                geom = c("point", "text"), repel = TRUE)
  print(p)
}


# ---- 5. Rotation oblimin sur k axes ----
k   <- 3
A   <- res$var$coord[, 1:k]
rot <- oblimin(A)
A_rot <- as.matrix(unclass(rot$loadings))
Phi   <- rot$Phi            # corrélations entre facteurs obliques
Phi

w <- res$call$marge.col     # masses des modalités
var_rot <- colSums(w * A_rot^2)
data.frame(facteur = paste0("F", 1:k),
           valeur_propre_avant = res$eig[1:k, 1],
           variance_apres = var_rot,
           pct_inertie_apres = 100 * var_rot / sum(res$eig[, 1]))

# Scores individuels (convention GPArotation : L = A %*% solve(t(Th)))
ind_rot <- res$ind$coord[, 1:k] %*% solve(t(rot$Th))
colnames(ind_rot) <- paste0("F", 1:k)

# Modalités dans l'espace tourné
mod <- as.data.frame(A_rot)
colnames(mod) <- paste0("F", 1:k)
mod$modalite <- rownames(A)

# ---- 6. Plans obliminés ----
plot_pair <- function(x, y)
  ggplot(mod, aes(.data[[x]], .data[[y]], label = modalite)) +
  geom_hline(yintercept = 0, lty = 2, col = "grey60") +
  geom_vline(xintercept = 0, lty = 2, col = "grey60") +
  geom_point(colour = "firebrick") + geom_text_repel(size = 3) +
  labs(x = x, y = y, title = paste("ACM, rotation oblimin :", x, "/", y)) +
  theme_minimal()
plot_pair("F1", "F2"); plot_pair("F2", "F3"); plot_pair("F1", "F3")






############ MODELES MULTIVARIES : ECHANTILLON GLOBAL #############
# Prérequis : data_age (préparé dans la partie 1), avec Age_Classe,
# les facteurs convertis (haven::as_factor) et les relevel() de référence.
# Packages : dplyr, MASS (glm.nb), openxlsx (write.xlsx)

# ---- 0. Sécurité : vérifier que les variables existent et que l'âge est bien en 2 classes ----
table(data_age$Age_Classe, useNA = "ifany")
levels(data_age$Age_Classe)            # "<6" (référence) puis ">=6"
sapply(data_age[c("E_ToutesSecu150721", "E_TousLogements150721",
                  "M_cl6.26param84", "E_I_0Entourage",
                  "E_H_ParentIsole", "E_D_Descol012019")], levels)


# ---- 1. Fonctions utilitaires ----

# Restreindre aux cas complets sur un ensemble de variables.
# Chaque outcome a 2 modèles avec des variables différentes : sans cette restriction,
# les deux modèles ne seraient pas ajustés sur les mêmes enfants et leurs AIC/BIC
# ne seraient pas comparables.
cas_complets <- function(data, vars) {
  data %>% filter(if_all(all_of(vars), ~ !is.na(.)))
}

# Ajustement binomiale négative (theta estimé par le modèle).
# Pour fixer theta comme dans les univariés, remplacer par :
#   glm(formule, data = d, family = negative.binomial(theta = 1))
ajuste_nb <- function(formule, d) glm.nb(formule, data = d)

# Ajustement logistique (outcome binaire, 2e modalité du facteur = événement)
ajuste_logit <- function(formule, d) glm(formule, data = d, family = binomial)

# Tableau des coefficients exponentiés : IRR (binomiale négative) ou OR (logistique)
# avec IC à 95 % de Wald et p-value
tableau_exp <- function(m, nom_estimation) {
  b  <- coef(m)
  se <- sqrt(diag(vcov(m)))
  tab <- data.frame(
    terme = names(b),
    estimation = round(exp(b), 2),
    IC_bas     = round(exp(b - 1.96 * se), 2),
    IC_haut    = round(exp(b + 1.96 * se), 2),
    p          = signif(2 * pnorm(-abs(b / se)), 3),
    row.names = NULL
  )
  names(tab)[names(tab) == "estimation"] <- nom_estimation
  tab
}


# ---- 2. Définition des modèles (variables imposées par la consigne) ----
# M1 et M2 pour chaque outcome. Centre et âge (< 6 / >= 6) sont toujours inclus.

# Outcome C (nombre de caries) : binomiale négative
vars_C_M1 <- c("I_Centre", "Age_Classe", "E_ToutesSecu150721", "E_TousLogements150721")
vars_C_M2 <- c("I_Centre", "Age_Classe", "M_cl6.26param84")

# Outcome CO (indice CO) : binomiale négative
vars_CO_M1 <- c("I_Centre", "Age_Classe", "E_ToutesSecu150721")
vars_CO_M2 <- c("I_Centre", "Age_Classe", "M_cl6.26param84")

# Outcome CC6 : logistique
vars_CC6_M1 <- c("I_Centre", "Age_Classe", "E_ToutesSecu150721", "E_I_0Entourage",
                 "E_H_ParentIsole", "E_D_Descol012019")
vars_CC6_M2 <- c("I_Centre", "Age_Classe", "M_cl6.26param84")


# ---- 3. Jeux de données par outcome (cas complets sur l'union des variables des 2 modèles) ----
d_C   <- cas_complets(data_age, c("C_Nbcaries", vars_C_M1,   vars_C_M2))
d_CO  <- cas_complets(data_age, c("C_IndiceCO", vars_CO_M1,  vars_CO_M2))
d_CC6 <- cas_complets(data_age, c("CC6",        vars_CC6_M1, vars_CC6_M2))
c(C = nrow(d_C), CO = nrow(d_CO), CC6 = nrow(d_CC6))   # effectifs analysés
table(d_CC6$CC6)                                        # événements CC6


# ---- 4. Ajustement des modèles ----
# reformulate(termes, reponse) construit la formule : reponse ~ terme1 + terme2 + ...
m_C_M1 <- ajuste_nb(reformulate(vars_C_M1, "C_Nbcaries"), d_C)
m_C_M2 <- ajuste_nb(reformulate(vars_C_M2, "C_Nbcaries"), d_C)

m_CO_M1 <- ajuste_nb(reformulate(vars_CO_M1, "C_IndiceCO"), d_CO)
m_CO_M2 <- ajuste_nb(reformulate(vars_CO_M2, "C_IndiceCO"), d_CO)

m_CC6_M1 <- ajuste_logit(reformulate(vars_CC6_M1, "CC6"), d_CC6)
m_CC6_M2 <- ajuste_logit(reformulate(vars_CC6_M2, "CC6"), d_CC6)

# Sorties détaillées dans la console
summary(m_C_M1);   summary(m_C_M2)
summary(m_CO_M1);  summary(m_CO_M2)
summary(m_CC6_M1); summary(m_CC6_M2)


# ---- 5. Tableaux de résultats (un par modèle) ----
tab_C_M1   <- tableau_exp(m_C_M1,   "IRR")
tab_C_M2   <- tableau_exp(m_C_M2,   "IRR")
tab_CO_M1  <- tableau_exp(m_CO_M1,  "IRR")
tab_CO_M2  <- tableau_exp(m_CO_M2,  "IRR")
tab_CC6_M1 <- tableau_exp(m_CC6_M1, "OR")
tab_CC6_M2 <- tableau_exp(m_CC6_M2, "OR")


# ---- 6. Résumé comparatif des modèles ----
# Pour un même outcome, M1 et M2 sont ajustés sur les mêmes enfants (cf. section 3),
# donc AIC et BIC sont comparables entre M1 et M2 (plus petit = meilleur compromis).
modeles <- list(
  "C_BINO_M1_secu_logement"        = list(m = m_C_M1,   f = vars_C_M1),
  "C_BINOM_M2_deprivation"          = list(m = m_C_M2,   f = vars_C_M2),
  "CO_BINOM_M1_secu"                = list(m = m_CO_M1,  f = vars_CO_M1),
  "CO_BINOM_M2_deprivation"         = list(m = m_CO_M2,  f = vars_CO_M2),
  "CC6_logit_M1_secu_entourage"  = list(m = m_CC6_M1, f = vars_CC6_M1),
  "CC6_logit_M2_deprivation"     = list(m = m_CC6_M2, f = vars_CC6_M2)
)

resume <- data.frame(
  onglet    = names(modeles),
  n         = sapply(modeles, function(x) nobs(x$m)),
  AIC       = round(sapply(modeles, function(x) AIC(x$m)), 1),
  BIC       = round(sapply(modeles, function(x) BIC(x$m)), 1),
  variables = sapply(modeles, function(x) paste(x$f, collapse = " + ")),
  row.names = NULL
)
resume


# ---- 7. Export Excel : un onglet par modèle + un onglet de résumé ----
# Les noms d'onglets sont limités à 31 caractères.
onglets <- list(
  "Resume_modeles"               = resume,
  "C_BINOM_M1_secu_logement"        = tab_C_M1,
  "C_BINOM_M2_deprivation"          = tab_C_M2,
  "CO_BINOM_M1_secu"                = tab_CO_M1,
  "CO_BINOM_M2_deprivation"         = tab_CO_M2,
  "CC6_logit_M1_secu_entourage"  = tab_CC6_M1,
  "CC6_logit_M2_deprivation"     = tab_CC6_M2
)
write.xlsx(onglets, "glm_multivaries.xlsx")






































################### VARIABLES POUR GLM #######################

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
  "E_L_MobilitéRecente", 
  "C_NbPassSaup365derniersJ",
  "M_cl6.26param84"
)


################ fonction pour afficher ODDS RATIO ###############

or_table <- function(m) {
  est <- cbind(OR = exp(coef(m)), exp(confint.default(m)))
  colnames(est) <- c("OR", "IC2.5", "IC97.5")
  round(cbind(est, p = summary(m)$coefficients[, 4]), 3)
}


################ GLM BN avec C et CO pour age (< 6/>6) ###################
options(na.action = "na.omit")


# ---- Age en classes ----
dataAgeClasse <- dataSAV %>%
  mutate(Age_Classe = cut(Age_An, breaks = c(-Inf, 6, Inf),
                          labels = c("<6", ">= 6"), right = FALSE))


glm_BN_C <- glm(C_Nbcaries ~ I_Centre + Age_Classe,
                data = dataAgeClasse, family = negative.binomial(theta = 1))
summary(glm_BN_C)
or_table(glm_BN_CO)

glm_BN_CO <- glm(C_IndiceCO ~ I_Centre + Age_Classe,
                data = dataAgeClasse, family = negative.binomial(theta = 1), na.action = na.omit)
summary(glm_BN_CO)
or_table(glm_BN_CO)




################ GLM logistique avec CC6 pour age (<6 / >=6) ###################
options(na.action = "na.omit")

# ---- Age en classes + CC6 en facteur binaire ----
dataAgeClasse <- dataSAV %>%
  mutate(Age_Classe = cut(Age_An, breaks = c(-Inf, 6, Inf),
                          labels = c("<6", ">=6"), right = FALSE),
         CC6 = haven::as_factor(CC6))

table(dataAgeClasse$CC6, useNA = "ifany")   # vérifier le codage (l'événement = 2e modalité)
table(dataAgeClasse$Age_Classe, dataAgeClasse$CC6, useNA = "ifany")

# ---- GLM logistique ----
glm_log_CC6 <- glm(CC6 ~ I_Centre + Age_Classe,
                   data = dataAgeClasse, family = binomial)
summary(glm_log_CC6)
 

# ---- Odds ratios avec IC à 95 % ----
exp(cbind(OR = coef(glm_log_CC6), confint.default(glm_log_CC6)))
or_table(glm_log_CC6)


######################## MV ###############################

# Variables imposées a priori
vars_forced <- c("I_Centre", "Age_An")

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

# Modèle de base : centre et âge
m_caries_base <- glm.nb(
  C_Nbcaries ~ I_Centre + Age_An,
  data = data_step
)
summary(m_caries_base)
# Modèle complet
m_caries_complet <- glm.nb(
  C_Nbcaries ~ I_Centre + Age_An +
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

# Modèle de base : centre et âge
m_co_base <- glm.nb(
  C_IndiceCO ~ I_Centre + Age_An,
  data = data_step
)

# Modèle complet
m_co_complet <- glm.nb(
  C_IndiceCO ~ I_Centre + Age_An +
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



# ---- 6. RESULTATS DES MODELES ----

summary(m_caries_AIC_up)
summary(m_caries_AIC_down)
summary(m_caries_BIC_up)
summary(m_caries_BIC_down)
summary(m_co_AIC_up)
summary(m_co_AIC_down)
summary(m_co_BIC_up)
summary(m_co_BIC_down)



broom::tidy(m_caries_AIC_down,
            exponentiate = TRUE,
            conf.int = TRUE)


# Composition des modeles
formula(m_caries_AIC_up)
formula(m_caries_AIC_down)
formula(m_caries_BIC_up)
formula(m_caries_BIC_down)

formula(m_co_AIC_up)
formula(m_co_AIC_down)
formula(m_co_BIC_up)
formula(m_co_BIC_down)


###################### GM NB ###########################
######################## MV LOGISTIQUE : CC6 ###############################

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






