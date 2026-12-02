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


setwd("C:\\Users\\leozw\\Desktop\\Analyse_Isis-main")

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
or_table(glm_BN_C)

glm_BN_CO <- glm(C_IndiceCO ~ I_Centre + Age_Classe,
                data = dataAgeClasse, family = negative.binomial(theta = 1), na.action = na.omit)
summary(glm_BN_CO)
or_table(glm_BN_CO)




################ GLM logistique avec CC6 pour age (<6 / >=6) ###################
options(na.action = "na.omit")

# ---- Age en classes + CC6 en facteur binaire ----
dataAgeClasse <- dataSAV %>%
  mutate(
    Age_Classe = cut(
      Age_An,
      breaks = c(-Inf, 6, Inf),
      labels = c("<6", ">=6"),
      right = FALSE
    ),
    CC6 = haven::as_factor(CC6)
  )

table(dataAgeClasse$CC6, useNA = "ifany")   # vérifier le codage (l'événement = 2e modalité)
table(dataAgeClasse$Age_Classe, dataAgeClasse$CC6, useNA = "ifany")

# ---- GLM logistique ----
glm_log_CC6 <- glm(CC6 ~ I_Centre + Age_Classe, data = dataAgeClasse, family = binomial)
summary(glm_log_CC6)


# ---- Odds ratios avec IC à 95 % ----
exp(cbind(OR = coef(glm_log_CC6), confint.default(glm_log_CC6)))
or_table(glm_log_CC6)


######################## MV ###############################

# Variables imposées a priori
vars_forced <- c("I_Centre", "Age_An")

# Variables candidates ENVU
vars_envu <- c(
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
  "E_A_0CarnetdeSante"
)

vars_analyse <- c(vars_forced, vars_envu, "C_Nbcaries", "C_IndiceCO")

# Enlever NA
data_step <- dataAgeClasse %>%
  dplyr::select(all_of(vars_analyse)) %>%
  filter(if_all(everything(), ~ !is.na(.)))
nrow(data_step)

# MODELE CARIES

# Modèle de base : centre et âge
m_caries_base <- glm.nb(C_Nbcaries ~ I_Centre + Age_An, data = data_step)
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
m_co_base <- glm.nb(C_IndiceCO ~ I_Centre + Age_An, data = data_step)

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
m_co_AIC_up <- stepAIC(m_co_base,
                       scope = list(lower = formula(m_co_base), upper = formula(m_co_complet)),
                       direction = "forward")

# AIC descendant
m_co_AIC_down <- stepAIC(
  m_co_complet,
  scope = list(lower = formula(m_co_base), upper = formula(m_co_complet)),
  direction = "backward"
)

# BIC ascendant
m_co_BIC_up <- stepAIC(
  m_co_base,
  scope = list(lower = formula(m_co_base), upper = formula(m_co_complet)),
  direction = "forward",
  k = log(nrow(data_step))
)

# BIC descendant
m_co_BIC_down <- stepAIC(
  m_co_complet,
  scope = list(lower = formula(m_co_base), upper = formula(m_co_complet)),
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


# ---- Outcome CC6 en facteur binaire (la 2e modalité est l'événement modélisé) ----
table(data_age$CC6, useNA = "ifany")   # vérifier le codage avant de continuer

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

vars_analyse <- c(vars_forced, vars_envu, "CC6")

# Enlever NA
data_step <- data_age %>%
  dplyr::select(all_of(vars_analyse)) %>%
  filter(if_all(everything(), ~ !is.na(.)))
nrow(data_step)
table(data_step$CC6)

# ---- Modèles de base et complet ----
m_base <- glm(CC6 ~ I_Centre + Age_Classe, data = data_step, family = binomial)
summary(m_base)

m_complet <- glm(as.formula(paste("CC6 ~", paste(
  c(vars_forced, vars_envu), collapse = " + "
))), data = data_step, family = binomial)

scope_cc6 <- list(lower = formula(m_base), upper = formula(m_complet))
n_step <- nrow(data_step)

# ---- Sélection pas à pas ----
# AIC ascendant
m_AIC_up   <- stepAIC(m_base, scope = scope_cc6, direction = "forward")
# AIC descendant
m_AIC_down <- stepAIC(m_complet, scope = scope_cc6, direction = "backward")
# BIC ascendant
m_BIC_up   <- stepAIC(m_base,
                      scope = scope_cc6,
                      direction = "forward",
                      k = log(n_step))
# BIC descendant
m_BIC_down <- stepAIC(m_complet,
                      scope = scope_cc6,
                      direction = "backward",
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
    paste(attr(
      terms(m), "term.labels"
    ), collapse = " + ")),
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
           data = data_age,
           family = binomial)
summary(m84)
or_table(m84)




#################### Les deux glm demandés #######################



age_secu <- glm(C_Nbcaries ~ Age_Classe + E_ToutesSecu150721,
                    data = data_age,
                    family = binomial)








############ GLM BN : AXES 1 ET 2 DE L'ACM (axes bruts) #############
# Scores des enfants (centrés-réduits) rattachés à data_age
# (data_age = lignes de dataSAV avec I_IPPIsisDents == 1, même ordre que l'ACM)
idx <- which(dataSAV$I_IPPIsisDents == 1)
stopifnot(length(idx) == nrow(data_age))
data_age$F1 <- as.numeric(scale(res$ind$coord[, 1]))[idx]
data_age$F2 <- as.numeric(scale(res$ind$coord[, 2]))[idx]

# Modèles : centre + âge (<6 / >=6) + F1 + F2
m_C_ACM  <- glm.nb(C_Nbcaries ~ I_Centre + Age_Classe + F1 + F2, data = data_age)
m_CO_ACM <- glm.nb(C_IndiceCO ~ I_Centre + Age_Classe + F1 + F2, data = data_age)

summary(m_C_ACM)
summary(m_CO_ACM)

# IRR (+1 écart-type) avec IC95 % et p
write.xlsx(
  list(
    C_BINOM_ACM  = tableau_exp(m_C_ACM, "IRR"),
    CO_BINOM_ACM = tableau_exp(m_CO_ACM, "IRR")
  ),
  "glm_multivaries_ACM.xlsx"
)
broom::tidy(m_C_ACM, exponentiate = TRUE, conf.int = TRUE)
broom::tidy(m_CO_ACM, exponentiate = TRUE, conf.int = TRUE)






############ GRAPHIQUES : indices C, CO et CC6 selon l'âge #############
# Utilise data_age (enfants avec I_IPPIsisDents == 1)

# ---- Nuage de points (jitter car valeurs entières) + courbe lissée ----
plot_nuage <- function(y, titre) {
  ggplot(data_age, aes(x = Age_An, y = .data[[y]])) +
    geom_jitter(
      width = 0.15,
      height = 0.15,
      alpha = 0.4,
      colour = "firebrick"
    ) +
    geom_smooth(method = "loess",
                colour = "black",
                fill = "grey80") +
    labs(x = "Âge (années)",
         y = titre,
         title = paste(titre, "selon l'âge")) +
    theme_minimal()
}
p_C  <- plot_nuage("C_Nbcaries", "Nombre de caries (C)")
p_CO <- plot_nuage("C_IndiceCO", "Indice CO")
p_C
p_CO

# ---- Colonnes : nombre d'enfants avec CC6 par année d'âge ----
# (événement = 2e modalité du facteur CC6)
d_cc6 <- data_age %>%
  filter(!is.na(CC6), !is.na(Age_An)) %>%
  group_by(Age = floor(Age_An)) %>%
  summarise(n_CC6 = sum(CC6 == levels(CC6)[2]), .groups = "drop")

p_CC6 <- ggplot(d_cc6, aes(x = factor(Age), y = n_CC6)) +
  geom_col(fill = "steelblue") +
  geom_text(aes(label = n_CC6), vjust = -0.4, size = 3.5) +
  labs(x = "Âge (années)", y = "Nombre d'enfants avec CC6", title = "Nombre d'enfants avec CC6 selon l'âge") +
  theme_minimal()
p_CC6

# ---- Export (optionnel) ----
ggsave("C_age.png",
       p_C,
       width = 7,
       height = 5,
       dpi = 300)
ggsave("CO_age.png",
       p_CO,
       width = 7,
       height = 5,
       dpi = 300)
ggsave(
  "CC6_age.png",
  p_CC6,
  width = 7,
  height = 5,
  dpi = 300
)




#Effectifs par age 
data_age %>%
  mutate(Age_entier = floor(Age_An)) %>%
  count(Age_entier, name = "Effectif") %>%
  arrange(Age_entier)





