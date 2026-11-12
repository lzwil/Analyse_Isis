################################### ACM ########################################

library(dplyr)
library(FactoMineR)
library(factoextra)
library(GPArotation)
library(ggplot2)
library(ggrepel)
library(haven)
library(writexl)



# ---- 1. Jeu de données (noms de variables d'origine) ----
vars_act <- c("E_A_0CarnetdeSante", "E_B_0SuiviMed", "E_ToutesSecu150721",
              "E_D_Descol012019", "E_TousLogements150721", "E_ToutesASE150721",
              "E_H_ParentIsole", "E_O_InsecuAliment", "E_I_0Entourage",
              "C_Nbcaries", "C_IndiceCO", "E_M_Allophonie", "E_L_MobilitéRecente")

# Variables indicatives (illustratives) : ne participent pas à la construction des axes
vars_sup <- c("C_Nbcaries", "C_IndiceCO", "C_IOTF3normal0", "C_NbPassSaup365derniersJ")

# Regrouper les indices caries et CO en classes
acm_df <- data6 %>%
  dplyr::select(all_of(vars_act)) %>%
  mutate(
    C_Nbcaries = cut(C_Nbcaries, c(-Inf, 0, 1, 2, Inf),
                     labels = c("0", "1", "2", ">=3")),
    C_IndiceCO = cut(C_IndiceCO, c(-Inf, 0, 1, 2, 4, Inf),
                     labels = c("0", "1", "2", "3-4", ">=5"))
  )

# Tout en facteur, modalités préfixées par le nom de la variable (NA conservés)
for (v in names(acm_df)) {
  f <- factor(acm_df[[v]])
  levels(f) <- paste0(v, "_", levels(f))
  acm_df[[v]] <- f
}
summary(acm_df)   # vérifier les effectifs de chaque modalité


# ---- 2. ACM (caries et CO en variables indicatives) ----
res <- MCA(acm_df, ncp = 50,
           quali.sup = which(names(acm_df) %in% vars_sup),
           graph = FALSE)
#explor(res)

# ---- 3. Valeurs propres ----
res$eig # Regarder la distribution des eigenvalue et leur pourcentage
res$var$coord
fviz_screeplot(res, addlabels = TRUE, ncp = 5)

# Modalités indicatives
res$quali.sup$coord    # coordonnées
res$quali.sup$v.test   # |v.test| > 2 : position significativement différente de l'origine
res$quali.sup$cos2

# ---- 4. Plans 1/2, 2/3, 1/3 (non tournés) ----
# fviz_mca_var trace un nuage où chaque point est une modalité active
# on prend les 25 les plus contributives
# plus un point est éloigné, plus la modalité est atypique par rapport à l'ensemble des enfants.
# couleur: contribution à la construction des deux axes affichés
# modalités indicatives ajoutées en bleu
for (ax in list(c(1,2), c(2,3), c(1,3))) {
  p <- fviz_mca_var(res, axes = ax, repel = TRUE, col.var = "contrib",
                    gradient.cols = c("grey60", "orange", "red"),
                    select.var = list(contrib = 35),
                    invisible = "quali.sup")
  p <- fviz_add(p, res$quali.sup$coord[, ax], color = "royalblue",
                geom = c("point", "text"), repel = TRUE)
  print(p)
}

# ---- 5. Rotation oblimin sur k axes (modalités actives) ----
k   <- 3
A   <- res$var$coord[, 1:k]
rot <- oblimin(A)
A_rot <- as.matrix(unclass(rot$loadings))
Phi   <- rot$Phi            # corrélations entre facteurs obliques
Phi

w <- res$call$marge.col     # masses des modalités actives
var_rot <- colSums(w * A_rot^2)
data.frame(facteur = paste0("F", 1:k),
           valeur_propre_avant = res$eig[1:k, 1],
           variance_apres = var_rot,
           pct_inertie_apres = 100 * var_rot / sum(res$eig[, 1]))

# Scores individuels (convention GPArotation : L = A %*% solve(t(Th)))
ind_rot <- res$ind$coord[, 1:k] %*% solve(t(rot$Th))
colnames(ind_rot) <- paste0("F", 1:k)

# Modalités actives dans l'espace tourné
mod <- as.data.frame(A_rot)
colnames(mod) <- paste0("F", 1:k)
mod$modalite <- rownames(A)
mod$type <- "active"

# Modalités indicatives projetées dans l'espace tourné (même transformation)
A_sup_rot <- res$quali.sup$coord[, 1:k] %*% solve(t(rot$Th))
mod_sup <- as.data.frame(A_sup_rot)
colnames(mod_sup) <- paste0("F", 1:k)
mod_sup$modalite <- rownames(res$quali.sup$coord)
mod_sup$type <- "indicative"

mod_all <- rbind(mod, mod_sup)

# ---- 6. Plans obliminés ----
plot_pair <- function(x, y)
  ggplot(mod_all, aes(.data[[x]], .data[[y]], label = modalite,
                      colour = type, shape = type)) +
  geom_hline(yintercept = 0, lty = 2, col = "grey60") +
  geom_vline(xintercept = 0, lty = 2, col = "grey60") +
  geom_point() + geom_text_repel(size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(active = "firebrick", indicative = "royalblue")) +
  labs(x = x, y = y, title = paste("ACM, rotation oblimin :", x, "/", y)) +
  theme_minimal()
plot_pair("F1", "F2"); plot_pair("F2", "F3"); plot_pair("F1", "F3")