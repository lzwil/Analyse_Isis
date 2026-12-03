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
library(irr)


setwd("C:\\Users\\leozw\\Desktop\\these_Isis")

# Lire fichier SPSS 
dataSAV <- read_sav("ENVURG DATA 03.09.26.sav")


# ---- Exclusion des 2 observations avec indice CO manquant ----
# C_IndiceCO est calculé à partir de C_Nbcaries et C_Nbcariestraitées.
# Les 2 valeurs manquantes de C_IndiceCO correspondent aux 2 valeurs
# manquantes de C_Nbcariestraitées.
# Ces observations sont exclues de l'ensemble des analyses.

n_avant <- nrow(dataSAV)

dataSAV <- dataSAV %>%
  filter(!is.na(C_Nbcariestraitées))

n_apres <- nrow(dataSAV)

cat("n_avant: ", n_avant)
cat("n_apres: ", n_apres)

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
dataSAV <- dataSAV[, vars_SAV] # Remettre les noms de modalités AVANT de filtrer
dataSAV <- dataSAV %>%
  mutate(across(
    c(E_ToutesSecu150721, E_TousLogements150721, #mettre ces variables en facteur
      M_cl6.26param84, E_ToutesASE150721),
    as_factor
  ))



# ============================================================
# Création d'un nouveau quintile de défavorisation
# Exclusion des logements instables et des personnes SDF
# ============================================================

dataSAV <- dataSAV %>%
  mutate(
    FDep15IRISquintile_new = if_else(
      E_TousLogements150721 %in% c("Logement instable", "SDF"),
      NA_real_,
      as.numeric(FDep15IRISquintile)
    )
  ) %>%
  mutate(
    APL17CC_new = if_else(
      E_TousLogements150721 %in% c("Logement instable", "SDF"),
      NA_real_,
      as.numeric(APL17CC)
    )
  )

# Vérification
count(dataSAV, FDep15IRISquintile)
count(dataSAV, FDep15IRISquintile_new)
count(dataSAV, APL17CC)
count(dataSAV, APL17CC_new)


############## Analyses univariées par classe d'age ####################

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
         "FDep15IRISquintile", "C_IOTF3normal0", "E_L_MobilitéRecente", "FDep15IRISquintile_new")
num <- c("Age_An", "M_param84", "FDep15IRIS", "APL17CC_new", "C_NbPassSaup365derniersJ")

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


# p global (test de Wald conjoint) pour les variables à >= 3 modalités (>= 2 coefficients).
# Le p est placé sur la 1re ligne de la variable, NA ailleurs.
p_global_col <- function(m, V = vcov(m)) {
  b   <- coef(m)
  ok  <- !is.na(b)
  asg <- attr(model.matrix(m), "assign")    # numéro de variable de chaque coefficient
  out <- rep(NA_real_, length(b))
  for (i in setdiff(unique(asg), 0)) {
    j <- which(asg == i & ok)
    if (length(j) >= 2) {
      stat <- drop(t(b[j]) %*% solve(V[j, j, drop = FALSE]) %*% b[j])
      out[min(j)] <- signif(pchisq(stat, df = length(j), lower.tail = FALSE), 3)
    }
  }
  out
}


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
             p = 2 * pnorm(-abs(b / se)),
             p_global = p_global_col(m, vcov(m, dispersion = 1)),   # <- ajouté
             row.names = NULL)[-1, ]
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


# ============================================================
# ANALYSE UNIVARIÉE TOUS ÂGES CONFONDUS
# ============================================================

# Un tableau par outcome (tous âges confondus)
tableaux_tous_ages <- list()

for (o in outcomes) {
  
  tab <- do.call(rbind, lapply(c(fac, num), function(x)
    tryCatch(
      uni_glm(o$y, x, data_age, o$type),
      error = function(e) NULL
    )
  ))
  
  tab[, c("estimation", "IC_bas", "IC_haut")] <-
    round(tab[, c("estimation", "IC_bas", "IC_haut")], 2)
  
  tab$p <- signif(tab$p, 3)
  
  names(tab)[names(tab) == "estimation"] <-
    if (o$type == "nb") "IRR" else "OR"
  
  tableaux_tous_ages[[o$nom]] <- tab
}

# Export Excel
write.xlsx(
  tableaux_tous_ages,
  "glm_univaries_tous_ages.xlsx"
)

################################### ACM ########################################


# ---- 1. Jeu de données pour l'ACM ----

# Variables actives
vars_act <- c(
  "E_A_0CarnetdeSante",
  "E_B_0SuiviMed",
  "E_ToutesSecu150721",
  "E_D_Descol012019",
  "E_TousLogements150721",
  "E_ToutesASE150721",
  "E_H_ParentIsole",
  "E_O_InsecuAliment",
  "E_I_0Entourage",
  "E_M_Allophonie",
  "E_L_MobilitéRecente",
  "C_IOTF3normal0",
  "M_cl6.26param84",
  "C_Nbcaries",
  "C_IndiceCO",
  "C_NbPassSaup365derniersJ"
)

# Variables supplémentaires (illustratives)
vars_sup <- c("C_Nbcaries", "C_IndiceCO", "M_cl6.26param84")


# Extraction des variables pour l'ACM
# Même population que les analyses univariées :
# enfants avec I_IPPIsisDents == 1

acm_df <- data_age %>%
  dplyr::select(all_of(vars_act))


# ---- 2. Fonctions de recodage ----

# Variables binaires : utilisation des valeurs originales 0 et 1
# afin de ne pas dépendre des libellés SPSS.

recode_binaire <- function(x, labels) {
  valeurs <- as.character(haven::zap_labels(x))
  
  factor(
    valeurs,
    levels = c("0", "1"),
    labels = labels
  )
}


# Variables qualitatives : remplacement des modalités SPSS
# par des libellés plus explicites.

recode_modalites <- function(x, correspondances) {
  
  valeurs <- as.character(haven::as_factor(x))
  
  for (ancienne in names(correspondances)) {
    valeurs[valeurs == ancienne] <- correspondances[[ancienne]]
  }
  
  factor(valeurs)
}


# ---- 3. Recodage des variables binaires ----

acm_df <- acm_df %>%
  mutate(
    
    # Carnet de santé
    E_A_0CarnetdeSante = recode_binaire(
      E_A_0CarnetdeSante,
      c("Possession d'un carnet de santé",
        "Défaut de carnet de santé")
    ),
    
    # Suivi médical
    E_B_0SuiviMed = recode_binaire(
      E_B_0SuiviMed,
      c("Suivi médical régulier",
        "Défaut de suivi médical")
    ),
    
    # Scolarisation
    E_D_Descol012019 = recode_binaire(
      E_D_Descol012019,
      c("Scolarisation",
        "Déscolarisation")
    ),
    
    # Structure familiale
    E_H_ParentIsole = recode_binaire(
      E_H_ParentIsole,
      c("Absence de Monoparentalité",
        "Monoparentalité")
    ),
    
    # Insécurité alimentaire
    E_O_InsecuAliment = recode_binaire(
      E_O_InsecuAliment,
      c("Absence d'insécurité alimentaire",
        "Insécurité alimentaire")
    ),
    
    # Entourage
    E_I_0Entourage = recode_binaire(
      E_I_0Entourage,
      c("Absence d'isolement social",
        "Isolement social")
    ),
    
    # Allophonie
    E_M_Allophonie = recode_binaire(
      E_M_Allophonie,
      c("Absence d'allophonie",
        "Allophonie")
    ),
    
    # Mobilité récente
    E_L_MobilitéRecente = recode_binaire(
      E_L_MobilitéRecente,
      c("Absence de migration récente",
        "Migration récente")
    )
  )


# ---- 4. Recodage des variables qualitatives ----

# Assurance santé
acm_df$E_ToutesSecu150721 <- recode_modalites(
  acm_df$E_ToutesSecu150721,
  c(
    "PUMA+Mutuelle" = "Régime général avec mutuelle",
    "PUMA+CMUc"     = "Régime général et CSS",
    "PUMA seule"    = "Régime général seul",
    "AME"           = "AME",
    "Pas de sécu"   = "Défaut d'assurance santé"
  )
)


# Conditions de logement
acm_df$E_TousLogements150721 <- recode_modalites(
  acm_df$E_TousLogements150721,
  c(
    "Logement personnel et salubre"   = "Logement stable et salubre",
    "Logement personnel et insalubre" = "Logement insalubre",
    "Logement instable"               = "Logement instable",
    "SDF"                             = "Sans-abrisme"
  )
)


# Suivi social / ASE
acm_df$E_ToutesASE150721 <- recode_modalites(
  acm_df$E_ToutesASE150721,
  c(
    "pas de besoin de suivi social" =
      "Suivi par un travailleur social non nécessaire",
    
    "suivi social" =
      "Suivi par un travailleur social en cours",
    
    "besoin de suivi social" =
      "Suivi par un travailleur social nécessaire"
  )
)


# Vulnérabilité / privation
acm_df$M_cl6.26param84 <- recode_modalites(
  acm_df$M_cl6.26param84,
  c(
    "No deprivation" = "Sans vulnérabilité sociale",
    "Mild deprivation" = "Vulnérabilité sociale légère",
    "Moderate deprivation" = "Vulnérabilité sociale modérée",
    "Severe deprivation" = "Vulnérabilité sociale sévère"
  )
)

# ---- 5. Regroupement des variables quantitatives en classes ----

# Nombre de caries : 0 / 1-2 / 3+
acm_df$C_Nbcaries <- cut(
  acm_df$C_Nbcaries,
  breaks = c(-Inf, 0, 1, 2, Inf),
  labels = c("C = 0", "C = 1", "C = 1", "C ≥ 3")
)

# Indice CO : 0 / 1 / 2 / 3-4 / 5+
acm_df$C_IndiceCO <- cut(
  acm_df$C_IndiceCO,
  breaks = c(-Inf, 0, 1, 2, 4, Inf),
  labels = c("CO = 0", "CO = 1", "CO = 2", "CO = 3-4", "CO ≥ 5")
)

acm_df$C_NbPassSaup365derniersJ <- cut(
  acm_df$C_NbPassSaup365derniersJ,
  breaks = c(-Inf, 0, 1, 2, 3, Inf),
  labels = c("0", "1", "2", "3", ">=4")
)

# ---- 6. Recodage des variables restantes ----

# IOTF : conservation des libellés SPSS
acm_df$C_IOTF3normal0 <- haven::as_factor(
  acm_df$C_IOTF3normal0
)



# ---- 7. Préfixer les modalités avec le nom original ----

for (v in names(acm_df)) {
  
  acm_df[[v]] <- droplevels(as.factor(acm_df[[v]]))
  
  levels(acm_df[[v]]) <- paste0(
    v, "_",
    levels(acm_df[[v]])
  )
}

# ---- 8. Vérifications ----

names(acm_df)

for (v in names(acm_df)) {
  cat("\n\n", v, "\n")
  print(table(acm_df[[v]], useNA = "ifany"))
}

# ---- 9. ACM ----

res <- MCA(
  acm_df,
  ncp = 50,
  quali.sup = which(names(acm_df) %in% vars_sup),
  graph = FALSE
)



# ---- 10. Nettoyage des étiquettes des modalités ----

nettoyer_modalites <- function(x) {
  
  for (v in vars_act) {
    prefixe <- paste0(v, "_")
    idx <- startsWith(x, prefixe)
    
    x[idx] <- substring(x[idx], nchar(prefixe) + 1)
    
    # Identifier les passages aux urgences
    if (v == "C_NbPassSaup365derniersJ") {
      x[idx] <- paste("Passages aux urgences :", x[idx])
    }
  }
  
  x
}

# Coordonnées des modalités actives
rownames(res$var$coord) <- nettoyer_modalites(
  rownames(res$var$coord)
)

# Coordonnées des modalités supplémentaires
if (!is.null(res$quali.sup)) {
  rownames(res$quali.sup$coord) <- nettoyer_modalites(
    rownames(res$quali.sup$coord)
  )
}

# Vérification
head(rownames(res$var$coord), 20)



# ---- 4. Plans 1/2, 2/3, 1/3 (non tournés) ----
# fviz_mca_var trace un nuage où chaque pointe est une modalité
# on prend les 15 les plus contributives
# plus un point est éloigné, plus la modalité est atypique par rapport à l’ensemble des enfants.
# couleur: contribution à la construction des deux axes affichés

for (ax in list(c(1, 2), c(2, 3), c(1, 3))) {
  
  p <- fviz_mca_var(
    res,
    axes = ax,
    repel = TRUE,
    col.var = "contrib",
    gradient.cols = c("grey60", "orange", "red"),
    invisible = "quali.sup"
  )
  
  p <- fviz_add(
    p,
    res$quali.sup$coord[, ax],
    color = "blue",
    geom = c("point", "text"),
    repel = TRUE
  )
  
  print(p)
}

# ---- 5. Matrice des coordonnées non tournées ----
k <- 3

A <- as.matrix(res$var$coord[, 1:k])

# Afficher les coordonnées des modalités sur les 3 premiers axes
round(A, 3)


A_export <- as.data.frame(A) %>%
  tibble::rownames_to_column(var = "Modalite") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

write.xlsx(
  A_export,
  "matrice_facteurs_ACM.xlsx",
  rowNames = FALSE
)







############ MODELES MULTIVARIES : INDICE C ET INDICE CO #############
# Population : data_age
# Analyses non pondérées
# Outcomes : C_Nbcaries et C_IndiceCO
# Packages : dplyr, MASS, openxlsx

# ---- 0. Vérification des variables ----

table(data_age$Age_Classe, useNA = "ifany")
levels(data_age$Age_Classe)

sapply(
  data_age[c("E_ToutesSecu150721", "M_cl6.26param84")],
  levels
)


# ---- 1. Fonction utilitaire ----

# Restriction aux cas complets
cas_complets <- function(data, vars) {
  data %>%
    filter(if_all(all_of(vars), ~ !is.na(.)))
}


# Extraction des p-values globales par variable
# ---- p global : test du rapport de vraisemblance ----
# Test global de chaque variable explicative
# Le p est placé sur la 1re ligne de la variable.

p_global_col <- function(m) {
  
  tests <- drop1(m, test = "Chisq")
  
  termes <- attr(terms(m), "term.labels")
  assign <- attr(model.matrix(m), "assign")
  
  b <- coef(m)
  p <- rep(NA_real_, length(b))
  
  for (i in seq_along(termes)) {
    
    indices <- which(assign == i & !is.na(b))
    
    if (length(indices) > 0) {
      p[indices[1]] <- tests[termes[i], "Pr(>Chi)"]
    }
  }
  
  p
}


# Tableau des coefficients exponentiés : IRR, IC95%, p et p_global
tableau_exp <- function(m, nom_estimation = "IRR") {
  
  b  <- coef(m)
  se <- sqrt(diag(vcov(m)))
  
  tab <- data.frame(
    terme = names(b),
    estimation = round(exp(b), 2),
    IC_bas = round(exp(b - 1.96 * se), 2),
    IC_haut = round(exp(b + 1.96 * se), 2),
    p = signif(2 * pnorm(-abs(b / se)), 3),
    p_global = signif(p_global_col(m), 3),
    row.names = NULL
  )
  
  names(tab)[names(tab) == "estimation"] <- nom_estimation
  
  tab
}


# ---- 2. Définition des modèles ----

# Outcome C : nombre de caries
vars_C_M1 <- c("Age_Classe", "E_ToutesSecu150721")
vars_C_M2 <- c("Age_Classe", "M_cl6.26param84")

# Outcome CO : indice CO
vars_CO_M1 <- c("Age_Classe", "E_ToutesSecu150721")
vars_CO_M2 <- c("Age_Classe", "M_cl6.26param84")


# ---- 3. Jeux de données par outcome ----

# Les deux modèles d'un même outcome sont ajustés sur les mêmes enfants.

d_C <- cas_complets(
  data_age,
  c("C_Nbcaries", vars_C_M1, vars_C_M2)
)

d_CO <- cas_complets(
  data_age,
  c("C_IndiceCO", vars_CO_M1, vars_CO_M2)
)

# Effectifs analysés
c(
  C = nrow(d_C),
  CO = nrow(d_CO)
)


# ---- 4. Ajustement des modèles ----

# Indice C : nombre de caries

m_C_M1 <- MASS::glm.nb(
  C_Nbcaries ~ Age_Classe + E_ToutesSecu150721,
  data = d_C
)

m_C_M2 <- MASS::glm.nb(
  C_Nbcaries ~ Age_Classe + M_cl6.26param84,
  data = d_C
)


# Indice CO

m_CO_M1 <- MASS::glm.nb(
  C_IndiceCO ~ Age_Classe + E_ToutesSecu150721,
  data = d_CO
)

m_CO_M2 <- MASS::glm.nb(
  C_IndiceCO ~ Age_Classe + M_cl6.26param84,
  data = d_CO
)


# ---- 5. Sorties détaillées ----

summary(m_C_M1)
summary(m_C_M2)

summary(m_CO_M1)
summary(m_CO_M2)


# ---- 6. Tableaux de résultats ----

tab_C_M1  <- tableau_exp(m_C_M1, "IRR")
tab_C_M2  <- tableau_exp(m_C_M2, "IRR")

tab_CO_M1 <- tableau_exp(m_CO_M1, "IRR")
tab_CO_M2 <- tableau_exp(m_CO_M2, "IRR")


# ---- 7. Résumé comparatif des modèles ----

modeles <- list(
  "C_M1_secu" = list(m = m_C_M1, f = vars_C_M1),
  "C_M2_deprivation" = list(m = m_C_M2, f = vars_C_M2),
  "CO_M1_secu" = list(m = m_CO_M1, f = vars_CO_M1),
  "CO_M2_deprivation" = list(m = m_CO_M2, f = vars_CO_M2)
)

resume <- data.frame(
  modele = names(modeles),
  n = sapply(modeles, function(x) nobs(x$m)),
  AIC = round(sapply(modeles, function(x) AIC(x$m)), 1),
  BIC = round(sapply(modeles, function(x) BIC(x$m)), 1),
  variables = sapply(
    modeles,
    function(x) paste(x$f, collapse = " + ")
  ),
  row.names = NULL
)

resume


# ---- 8. Export Excel ----

onglets <- list(
  "Resume_modeles" = resume,
  "C_M1_secu" = tab_C_M1,
  "C_M2_deprivation" = tab_C_M2,
  "CO_M1_secu" = tab_CO_M1,
  "CO_M2_deprivation" = tab_CO_M2
)

openxlsx::write.xlsx(
  onglets,
  "glm_multivaries_C_CO.xlsx",
  overwrite = TRUE
)




################### KAPPA  #####################

# Garder les observations complètes
data_kappa <- data_age %>%
  dplyr::filter(
    !is.na(FDep15IRISquintile_new),
    !is.na(M_cl6.26param84)
  )

# Kappa de Cohen pondéré (poids quadratiques)
kappa_result <- irr::kappa2(
  data_kappa %>%
    dplyr::select(FDep15IRISquintile_new, M_cl6.26param84),
  weight = "squared"
)

kappa_result





############################################################
# NOUVEAUX MODELES MULTIVARIES – FRENCHCHILD INDEX
# Vérification préalable des variables
############################################################

# Variables du niveau 1
vars_niveau1 <- c(
  "E_TousLogements150721",
  "E_O_InsecuAliment"
)

# Variables du niveau 3
vars_niveau3 <- c(
  "E_ToutesASE150721",
  "E_H_ParentIsole",
  "E_I_0Entourage",
  "E_L_MobilitéRecente"
)

# Vérifier les variables disponibles
vars_a_verifier <- c(
  "Age_Classe",
  "C_Nbcaries",
  "C_IndiceCO",
  vars_niveau1,
  vars_niveau3
)

setdiff(vars_a_verifier, names(data_age))

# Vérifier les modalités et effectifs
for (v in c(vars_niveau1, vars_niveau3)) {
  
  cat("\n----------------------------------\n")
  cat("VARIABLE :", v, "\n")
  cat("----------------------------------\n")
  
  print(table(data_age[[v]], useNA = "ifany"))
  print(levels(data_age[[v]]))
}

# Vérifier la répartition de l'âge
table(data_age$Age_Classe, useNA = "ifany")

# Vérifier les effectifs des deux outcomes
summary(data_age$C_Nbcaries)
summary(data_age$C_IndiceCO)

# Vérifier les données manquantes
colSums(
  is.na(data_age[, vars_a_verifier])
)


############################################################
# PREPARATION DES DONNEES POUR LES MODELES
############################################################

# Niveau 1 : âge + logement + insécurité alimentaire
d_C_N1 <- data_age %>%
  dplyr::select(
    C_Nbcaries,
    Age_Classe,
    E_TousLogements150721,
    E_O_InsecuAliment
  ) %>%
  tidyr::drop_na()

d_CO_N1 <- data_age %>%
  dplyr::select(
    C_IndiceCO,
    Age_Classe,
    E_TousLogements150721,
    E_O_InsecuAliment
  ) %>%
  tidyr::drop_na()


# Niveau 3 : âge + ASE + parent isolé + entourage + mobilité
d_C_N3 <- data_age %>%
  dplyr::select(
    C_Nbcaries,
    Age_Classe,
    E_ToutesASE150721,
    E_H_ParentIsole,
    E_I_0Entourage,
    E_L_MobilitéRecente
  ) %>%
  tidyr::drop_na()

d_CO_N3 <- data_age %>%
  dplyr::select(
    C_IndiceCO,
    Age_Classe,
    E_ToutesASE150721,
    E_H_ParentIsole,
    E_I_0Entourage,
    E_L_MobilitéRecente
  ) %>%
  tidyr::drop_na()


# Vérification des effectifs
cat("Niveau 1 - C :", nrow(d_C_N1), "\n")
cat("Niveau 1 - CO :", nrow(d_CO_N1), "\n")
cat("Niveau 3 - C :", nrow(d_C_N3), "\n")
cat("Niveau 3 - CO :", nrow(d_CO_N3), "\n")



############################################################
# MODELES COMPLETS – NIVEAU 1
############################################################

m_C_N1 <- MASS::glm.nb(
  C_Nbcaries ~ Age_Classe +
    E_TousLogements150721 +
    E_O_InsecuAliment,
  data = d_C_N1
)

m_CO_N1 <- MASS::glm.nb(
  C_IndiceCO ~ Age_Classe +
    E_TousLogements150721 +
    E_O_InsecuAliment,
  data = d_CO_N1
)


############################################################
# MODELES COMPLETS – NIVEAU 3
############################################################

m_C_N3 <- MASS::glm.nb(
  C_Nbcaries ~ Age_Classe +
    E_ToutesASE150721 +
    E_H_ParentIsole +
    E_I_0Entourage +
    E_L_MobilitéRecente,
  data = d_C_N3
)

m_CO_N3 <- MASS::glm.nb(
  C_IndiceCO ~ Age_Classe +
    E_ToutesASE150721 +
    E_H_ParentIsole +
    E_I_0Entourage +
    E_L_MobilitéRecente,
  data = d_CO_N3
)


############################################################
# AIC ET BIC
############################################################

AIC(m_C_N1, m_CO_N1, m_C_N3, m_CO_N3)

BIC(m_C_N1, m_CO_N1, m_C_N3, m_CO_N3)


############################################################
# SIGNIFICATIVITE GLOBALE DES VARIABLES
############################################################

drop1(m_C_N1, test = "Chisq")
drop1(m_CO_N1, test = "Chisq")

drop1(m_C_N3, test = "Chisq")
drop1(m_CO_N3, test = "Chisq")


############################################################
# SELECTION AIC – NIVEAU 3
# L'âge reste forcé dans tous les modèles
############################################################

# Modèle minimal : âge seul
m_C_N3_min <- MASS::glm.nb(
  C_Nbcaries ~ Age_Classe,
  data = d_C_N3
)

m_CO_N3_min <- MASS::glm.nb(
  C_IndiceCO ~ Age_Classe,
  data = d_CO_N3
)

# Sélection ascendante
m_C_N3_forward <- MASS::stepAIC(
  m_C_N3_min,
  scope = list(
    lower = formula(m_C_N3_min),
    upper = formula(m_C_N3)
  ),
  direction = "forward",
  trace = TRUE
)

m_CO_N3_forward <- MASS::stepAIC(
  m_CO_N3_min,
  scope = list(
    lower = formula(m_CO_N3_min),
    upper = formula(m_CO_N3)
  ),
  direction = "forward",
  trace = TRUE
)

############################################################
# SELECTION DESCENDANTE – NIVEAU 3
# Age_Classe est obligatoire
############################################################

m_C_N3_backward <- MASS::stepAIC(
  m_C_N3,
  scope = list(
    lower = C_Nbcaries ~ Age_Classe,
    upper = formula(m_C_N3)
  ),
  direction = "backward",
  trace = TRUE
)

m_CO_N3_backward <- MASS::stepAIC(
  m_CO_N3,
  scope = list(
    lower = C_IndiceCO ~ Age_Classe,
    upper = formula(m_CO_N3)
  ),
  direction = "backward",
  trace = TRUE
)


############################################################
# COMPARAISON DES MODELES FINAUX
############################################################

# Niveau 1 : modèles complets
AIC(m_C_N1, m_CO_N1)

formula(m_C_N1)
formula(m_CO_N1)

# Niveau 3 : modèles sélectionnés
AIC(
  m_C_N3_forward,
  m_C_N3_backward,
  m_CO_N3_forward,
  m_CO_N3_backward
)

# Formules finales
formula(m_C_N3_forward)
formula(m_C_N3_backward)

formula(m_CO_N3_forward)
formula(m_CO_N3_backward)

############################################################
# TABLEAUX DES IRR ET IC95%
############################################################

extraire_IRR <- function(modele) {
  
  coefs <- summary(modele)$coefficients
  
  resultat <- data.frame(
    Variable = rownames(coefs),
    IRR = exp(coefs[, "Estimate"]),
    IC95_inf = exp(coefs[, "Estimate"] -
                     1.96 * coefs[, "Std. Error"]),
    IC95_sup = exp(coefs[, "Estimate"] +
                     1.96 * coefs[, "Std. Error"]),
    p_value = coefs[, "Pr(>|z|)"],
    row.names = NULL
  )
  
  resultat[-1, ] # Exclure l'intercept
}


# Modèles finaux
resultats_IRR <- list(
  C_Niveau1 = extraire_IRR(m_C_N1),
  CO_Niveau1 = extraire_IRR(m_CO_N1),
  C_Niveau3 = extraire_IRR(m_C_N3_forward),
  CO_Niveau3 = extraire_IRR(m_CO_N3_forward)
)

# Afficher les résultats
resultats_IRR
levels(data_age$E_ToutesASE150721)








# ---- Modèles finaux à exporter ----

modeles_finaux <- list(
  "Niveau1_C"  = m_C_N1,
  "Niveau1_CO" = m_CO_N1,
  "Niveau3_C"  = m_C_N3_backward,
  "Niveau3_CO" = m_CO_N3_backward
)

# ---- Extraction des tableaux ----

onglets <- list()

# Tableau récapitulatif
resume <- data.frame(
  modele = names(modeles_finaux),
  n = sapply(modeles_finaux, nobs),
  AIC = round(sapply(modeles_finaux, AIC), 1),
  BIC = round(sapply(modeles_finaux, BIC), 1),
  row.names = NULL
)

onglets[["Resume_modeles"]] <- resume

# Un tableau de résultats par modèle
for (nom in names(modeles_finaux)) {
  
  tab <- tableau_exp(modeles_finaux[[nom]], "IRR")
  
  # Identification des variables associées aux coefficients
  matrice <- model.matrix(modeles_finaux[[nom]])
  assignation <- attr(matrice, "assign")
  termes <- attr(terms(modeles_finaux[[nom]]), "term.labels")
  
  correspondance <- data.frame(
    terme = colnames(matrice),
    Variable = c("(Intercept)", termes)[assignation + 1]
  )
  
  tab <- tab %>%
    dplyr::left_join(correspondance, by = "terme") %>%
    dplyr::filter(terme != "(Intercept)") %>%
    dplyr::select(
      Variable,
      Modalite = terme,
      IRR,
      IC_bas,
      IC_haut,
      p,
      p_global
    )
  
  onglets[[nom]] <- tab
}

# ---- Export Excel ----

openxlsx::write.xlsx(
  onglets,
  "Resultats_modeles_multivaries_finaux.xlsx",
  overwrite = TRUE
)

