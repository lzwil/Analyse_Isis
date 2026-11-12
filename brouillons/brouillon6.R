
options(na.action = "na.fail")

# --- Cluster ---
n_cores <- max(1, detectCores() - 1)          # on laisse un cœur libre
clust <- makeCluster(n_cores, type = "PSOCK")

# Chaque worker est une session R vierge : il faut lui donner
# les packages et les données utilisées par le modèle
clusterEvalQ(clust, {
  library(MASS)
  library(MuMIn)
})
clusterExport(clust, "data_step")             # glm.nb a été appelé avec data = data_step

# --- Caries ---
dd_aic <- dredge(
  m_caries_complet,
  fixed   = ~ I_Centre + Age_An,
  rank    = "AIC",
  cluster = clust
)

dd_bic <- dredge(
  m_caries_complet,
  fixed   = ~ I_Centre + Age_An,
  rank    = "BIC",
  cluster = clust
)

# --- Indice CO (mêmes workers, mêmes données) ---
dd_co_aic <- dredge(m_co_complet, fixed = ~ I_Centre + Age_An, rank = "AIC", cluster = clust)
dd_co_bic <- dredge(m_co_complet, fixed = ~ I_Centre + Age_An, rank = "BIC", cluster = clust)

stopCluster(clust)   # toujours fermer le cluster à la fin

head(dd_aic, 10)
head(dd_bic, 10)
subset(dd_aic, delta < 2)

best_aic <- get.models(dd_aic, 1)[[1]]
best_bic <- get.models(dd_bic, 1)[[1]]
summary(best_bic)

dd <- dredge(m_caries_complet, fixed = ~ I_Centre + Age_An,
             rank = "AIC", extra = "BIC", cluster = clust)
dd_bic <- dd[order(dd$BIC), ]   # tri par BIC
head(dd_bic, 10)