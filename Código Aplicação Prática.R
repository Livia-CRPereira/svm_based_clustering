# ============================================================
# Código da parte de aplicação prática do seminário de SVC
# Guilherme Bueno de Andrade Motta
# Data de entrega: 02/12/2026
# ============================================================

library(ggplot2)
library(readr)
library(dplyr)
library(tidyr)
library(mlbench)
library(quadprog)
library(igraph)
library(gridExtra)
library(grid)

set.seed(42)

# -----------------------------------------------------------------
# Importando o dataset (primeiro como csv para ter salvo no git)
# -----------------------------------------------------------------

data(BreastCancer)

bc <- na.omit(BreastCancer[, -1])
X_num <- as.data.frame(lapply(bc[, 1:9], function(col) as.numeric(as.character(col))))
df_bc <- data.frame(X_num, Class = bc$Class)

write.csv(df_bc, "breast_cancer.csv", row.names = FALSE)

# -----------------------------------------------------------------
# Gráficos exploratórios e projeção PCA para visualização
# -----------------------------------------------------------------

bc <- read.csv("breast_cancer.csv")
bc$Class <- as.factor(bc$Class)

ggplot(bc, aes(x = Cell.size, y = Cell.shape, color = Class)) +
  geom_jitter(width = 0.2, height = 0.2, alpha = 0.65, size = 2) +
  labs(title = "Dispersão - Breast Cancer", x = "Cell.size", y = "Cell.shape", color = "Classe (ref.)") +
  theme_minimal()

X_scaled <- scale(bc[, 1:9])
x_scaled_df <- as.data.frame(X_scaled)
x_scaled_df$Class <- bc$Class

ggplot(x_scaled_df, aes(x = Cell.size, y = Cell.shape, color = Class)) +
  geom_jitter(width = 0.1, height = 0.1, alpha = 0.65, size = 2) +
  labs(title = "Dispersão padronizada - Breast Cancer", x = "Cell.size (padronizado)", y = "Cell.shape (padronizado)", color = "Classe (ref.)") +
  theme_minimal()

pca <- prcomp(X_scaled, center = FALSE, scale. = FALSE)
df_pca <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], Class = bc$Class)

# -----------------------------------------------------------------
# Support Vector Clustering (SVC - Ben-Hur et al., 2001)
# -----------------------------------------------------------------

rbf_kernel <- function(A, B, q) {
  A <- as.matrix(A)
  B <- as.matrix(B)
  dist2 <- outer(rowSums(A^2), rowSums(B^2), "+") - 2 * (A %*% t(B))
  dist2 <- pmax(dist2, 0)
  exp(-q * dist2)
}

svc_fit <- function(X, q = 0.15, nu = 0.05, n_seg_pts = 6, min_cluster_size = 10) {
  X <- as.matrix(X)
  n <- nrow(X)
  C <- 1 / (n * nu)
  
  K <- rbf_kernel(X, X, q)
  P <- 2 * (K + diag(1e-8, n))
  d <- diag(K)
  
  Amat <- cbind(
    rep(1, n),
    diag(n),
    -diag(n)
  )
  bvec <- c(1, rep(0, n), rep(-C, n))
  
  sol <- solve.QP(Dmat = P, dvec = d, Amat = Amat, bvec = bvec, meq = 1)
  alpha <- pmax(sol$solution, 0)
  
  sv_idx <- which(alpha > 1e-6 & alpha < C - 1e-6)
  if (length(sv_idx) == 0) {
    sv_idx <- which(alpha > 1e-6)
  }
  
  active_idx <- which(alpha > 1e-9)
  alpha_act <- alpha[active_idx]
  X_act <- X[active_idx, , drop = FALSE]
  term_quad <- as.numeric(t(alpha_act) %*% K[active_idx, active_idx, drop = FALSE] %*% alpha_act)
  
  dist2_fn <- function(M) {
    M <- as.matrix(M)
    K_MX <- rbf_kernel(M, X_act, q)
    term_cross <- as.numeric(K_MX %*% alpha_act)
    pmax(1 - 2 * term_cross + term_quad, 0)
  }
  
  R2 <- max(dist2_fn(X[sv_idx, , drop = FALSE]))
  R2_lim <- R2 + 1e-12
  R <- sqrt(R2)
  
  adj <- matrix(0L, nrow = n, ncol = n)
  ts <- seq(0, 1, length.out = n_seg_pts + 2)[-c(1, n_seg_pts + 2)]
  
  for (i in seq_len(n - 1)) {
    js <- (i + 1):n
    m_pairs <- length(js)
    diff_ij <- sweep(X[js, , drop = FALSE], 2, X[i, ], "-")
    pts_all <- matrix(0, nrow = m_pairs * length(ts), ncol = ncol(X))
    for (k in seq_along(ts)) {
      idx_rows <- seq.int(from = (k - 1) * m_pairs + 1, length.out = m_pairs)
      pts_all[idx_rows, ] <- sweep(diff_ij * ts[k], 2, X[i, ], "+")
    }
    
    d2_vals <- matrix(dist2_fn(pts_all), nrow = length(ts), ncol = m_pairs, byrow = TRUE)
    ok <- colSums(d2_vals > R2_lim) == 0L
    adj[i, js[ok]] <- 1L
    adj[js[ok], i] <- 1L
  }
  
  g <- graph_from_adjacency_matrix(adj, mode = "undirected", diag = FALSE)
  comp <- components(g)
  
  # Destaca clusters com pelo menos min_cluster_size pontos; menores viram "Isolados/Ruído"
  grandes <- which(comp$csize >= min_cluster_size)
  mem_raw <- comp$membership
  rotulos <- ifelse(
    mem_raw %in% grandes,
    paste0("Cluster ", match(mem_raw, grandes)),
    "Isolados/Ruído"
  )
  n_principais <- length(grandes)
  
  list(
    cluster = factor(rotulos),
    cluster_bruto = factor(comp$membership),
    n_clusters_principais = as.integer(n_principais),
    n_clusters_brutos = as.integer(comp$no),
    csize_bruto = comp$csize,
    alpha = alpha,
    sv_idx = which(alpha > 1e-6),
    R = R,
    q = q,
    nu = nu,
    adj = adj,
    dist2_fn = dist2_fn
  )
}

# Grade mais ampla de q e nu (n_seg_pts = 4 para rodar rápido)
grade_svc <- expand.grid(
  q = c(0.05, 0.15, 0.30, 0.50),
  nu = c(0.01, 0.05, 0.10, 0.15)
)

grade_svc$n_principais <- vapply(seq_len(nrow(grade_svc)), function(i) {
  svc_fit(X_scaled, q = grade_svc$q[i], nu = grade_svc$nu[i], n_seg_pts = 4, min_cluster_size = 10)$n_clusters_principais
}, integer(1))

grade_svc$n_brutos <- vapply(seq_len(nrow(grade_svc)), function(i) {
  svc_fit(X_scaled, q = grade_svc$q[i], nu = grade_svc$nu[i], n_seg_pts = 4, min_cluster_size = 10)$n_clusters_brutos
}, integer(1))

grade_svc

# Escolhe uma configuração com >= 2 clusters principais (ou a última se todas derem 1)
idx_bom <- which(grade_svc$n_principais >= 2)
if (length(idx_bom) > 0) {
  sel <- idx_bom[1]
} else {
  sel <- nrow(grade_svc)
}

svc_mod <- svc_fit(
  X_scaled,
  q = grade_svc$q[sel],
  nu = grade_svc$nu[sel],
  n_seg_pts = 6,
  min_cluster_size = 10
)

df_pca$Cluster <- svc_mod$cluster

table(Cluster = svc_mod$cluster)
table(Cluster = svc_mod$cluster, Classe_Referencia = bc$Class)
svc_mod$adj[1:8, 1:8]

# -----------------------------------------------------------------
# Gráficos do Support Vector Clustering
# -----------------------------------------------------------------

# 1. Clusters principais no plano PCA
sv_pca <- df_pca[svc_mod$sv_idx, ]

ggplot(df_pca, aes(x = PC1, y = PC2, color = Cluster)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_point(data = sv_pca, aes(x = PC1, y = PC2), shape = 21, size = 3.6, stroke = 1, color = "black") +
  labs(
    title = "SVC no Plano PCA (Clusters Principais)",
    subtitle = paste0("q = ", svc_mod$q, " | nu = ", svc_mod$nu, " | Grupos (>=10): ", svc_mod$n_clusters_principais, " | Círculos = SV"),
    x = "PC1",
    y = "PC2",
    color = "Grupo"
  ) +
  theme_minimal()

# 2. Comparação externa: Cluster encontrado vs. Classe real
df_comp <- as.data.frame(table(Cluster = svc_mod$cluster, Classe = bc$Class))

ggplot(df_comp, aes(x = Cluster, y = Freq, fill = Classe)) +
  geom_col(position = "stack", width = 0.55) +
  geom_text(aes(label = Freq), position = position_stack(vjust = 0.5), color = "white", fontface = "bold", size = 4) +
  labs(
    title = "Classe Real por Grupo SVC",
    subtitle = "Rótulos usados apenas para comparação externa",
    x = "Grupo SVC",
    y = "Observações",
    fill = "Classe"
  ) +
  theme_minimal()

# 3. Sensibilidade do número de clusters principais a q e nu
ggplot(grade_svc, aes(x = factor(q), y = factor(nu), fill = n_principais)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = n_principais), size = 4.5, fontface = "bold") +
  labs(
    title = "Clusters Principais (>=10 obs.) por q e nu",
    x = "Largura do kernel RBF (q)",
    y = "Parâmetro nu",
    fill = "Grupos"
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())

# 4. Matriz de adjacência (heatmap ordenado por cluster) para os slides
idx_amostra <- seq_len(min(120, nrow(svc_mod$adj)))
ordem <- order(svc_mod$cluster[idx_amostra])
sub_adj <- svc_mod$adj[idx_amostra[ordem], idx_amostra[ordem]]

df_adj <- expand.grid(
  i = seq_len(nrow(sub_adj)),
  j = seq_len(ncol(sub_adj))
)
df_adj$conectado <- factor(as.vector(sub_adj), levels = c(0, 1), labels = c("Não (0)", "Sim (1)"))

png("matriz_adjacencia_slide.png", width = 900, height = 800, res = 150)
ggplot(df_adj, aes(x = j, y = i, fill = conectado)) +
  geom_tile() +
  scale_y_reverse() +
  scale_fill_manual(values = c("Não (0)" = "#f4f6f9", "Sim (1)" = "#2b6cb0")) +
  labs(
    title = "Matriz de Adjacência do SVC (120 obs. ordenadas por grupo)",
    subtitle = "1 = segmento entre pontos permanece dentro da esfera de raio R",
    x = "Observação j",
    y = "Observação i",
    fill = "Conexão"
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())
dev.off()

# -----------------------------------------------------------------
# Imagem da amostra do dataset para os slides
# -----------------------------------------------------------------

amostra <- head(bc[, c(1:5, 10)], 6)

png("print_dataset_slide.png", width = 1100, height = 380, res = 150)
grid.table(amostra, rows = NULL)
dev.off()

# -----------------------------------------------------------------
# Gerando e salvando make_moons.csv
# -----------------------------------------------------------------

make_moons <- function(n_samples = 200, noise = 0.08, seed = 42) {
  set.seed(seed)
  n_half <- floor(n_samples / 2)
  n_other <- n_samples - n_half
  
  theta1 <- seq(0, pi, length.out = n_half)
  m1 <- cbind(cos(theta1), sin(theta1))
  
  theta2 <- seq(0, pi, length.out = n_other)
  m2 <- cbind(1 - cos(theta2), 1 - sin(theta2) - 0.5)
  
  X <- rbind(m1, m2)
  if (noise > 0) {
    X <- X + matrix(rnorm(length(X), mean = 0, sd = noise), ncol = 2)
  }
  
  y <- c(rep(0L, n_half), rep(1L, n_other))
  data.frame(x1 = X[, 1], x2 = X[, 2], y = factor(y))
}

moons <- make_moons(n_samples = 200, noise = 0.08, seed = 42)
write.csv(moons, "make_moons.csv", row.names = FALSE)

df_moons <- read.csv("make_moons.csv")
df_moons$y <- as.factor(df_moons$y)

# Dispersão exploratória
ggplot(df_moons, aes(x = x1, y = x2, color = y)) +
  geom_point(size = 2.3, alpha = 0.85) +
  labs(
    title = "Dispersão - Make Moons",
    subtitle = "Rótulos exibidos apenas como referência externa",
    x = "x1",
    y = "x2",
    color = "Classe (ref.)"
  ) +
  theme_minimal()

X_scaled <- scale(df_moons[, 1:2])

# -----------------------------------------------------------------
# Support Vector Clustering (SVC - Ben-Hur et al., 2001)
# -----------------------------------------------------------------

rbf_kernel <- function(A, B, q) {
  A <- as.matrix(A)
  B <- as.matrix(B)
  dist2 <- outer(rowSums(A^2), rowSums(B^2), "+") - 2 * (A %*% t(B))
  dist2 <- pmax(dist2, 0)
  exp(-q * dist2)
}

svc_fit <- function(X, q = 3, nu = 0.03, n_seg_pts = 8, min_cluster_size = 5) {
  X <- as.matrix(X)
  n <- nrow(X)
  C <- 1 / (n * nu)
  
  K <- rbf_kernel(X, X, q)
  P <- 2 * (K + diag(1e-8, n))
  d <- diag(K)
  
  Amat <- cbind(
    rep(1, n),
    diag(n),
    -diag(n)
  )
  bvec <- c(1, rep(0, n), rep(-C, n))
  
  sol <- solve.QP(Dmat = P, dvec = d, Amat = Amat, bvec = bvec, meq = 1)
  alpha <- pmax(sol$solution, 0)
  
  sv_idx <- which(alpha > 1e-6)
  free_sv <- which(alpha > 1e-5 & alpha < C - 1e-5)
  
  active_idx <- which(alpha > 1e-9)
  alpha_act <- alpha[active_idx]
  X_act <- X[active_idx, , drop = FALSE]
  term_quad <- as.numeric(t(alpha_act) %*% K[active_idx, active_idx, drop = FALSE] %*% alpha_act)
  
  dist2_fn <- function(M) {
    M <- as.matrix(M)
    K_MX <- rbf_kernel(M, X_act, q)
    term_cross <- as.numeric(K_MX %*% alpha_act)
    pmax(1 - 2 * term_cross + term_quad, 0)
  }
  
  # Raio R calculado sobre os vetores de suporte livres (0 < alpha < C)
  if (length(free_sv) > 0) {
    R2 <- max(dist2_fn(X[free_sv, , drop = FALSE]))
  } else {
    R2 <- max(dist2_fn(X[sv_idx, , drop = FALSE]))
  }
  R2_lim <- R2 + 1e-12
  R <- sqrt(R2)
  
  adj <- matrix(0L, nrow = n, ncol = n)
  ts <- seq(0, 1, length.out = n_seg_pts + 2)[-c(1, n_seg_pts + 2)]
  
  for (i in seq_len(n - 1)) {
    js <- (i + 1):n
    m_pairs <- length(js)
    diff_ij <- sweep(X[js, , drop = FALSE], 2, X[i, ], "-")
    pts_all <- matrix(0, nrow = m_pairs * length(ts), ncol = ncol(X))
    for (k in seq_along(ts)) {
      idx_rows <- seq.int(from = (k - 1) * m_pairs + 1, length.out = m_pairs)
      pts_all[idx_rows, ] <- sweep(diff_ij * ts[k], 2, X[i, ], "+")
    }
    
    d2_vals <- matrix(dist2_fn(pts_all), nrow = length(ts), ncol = m_pairs, byrow = TRUE)
    ok <- colSums(d2_vals > R2_lim) == 0L
    adj[i, js[ok]] <- 1L
    adj[js[ok], i] <- 1L
  }
  
  g <- graph_from_adjacency_matrix(adj, mode = "undirected", diag = FALSE)
  comp <- components(g)
  
  grandes <- which(comp$csize >= min_cluster_size)
  mem_raw <- comp$membership
  rotulos <- ifelse(
    mem_raw %in% grandes,
    paste0("Cluster ", match(mem_raw, grandes)),
    "Isolados/Ruído"
  )
  
  list(
    cluster = factor(rotulos),
    cluster_bruto = factor(comp$membership),
    n_clusters_principais = as.integer(length(grandes)),
    n_clusters_brutos = as.integer(comp$no),
    csize_bruto = comp$csize,
    alpha = alpha,
    sv_idx = sv_idx,
    R = R,
    q = q,
    nu = nu,
    adj = adj,
    dist2_fn = dist2_fn
  )
}

# Grade de q e nu no make_moons
grade_svc <- expand.grid(
  q = c(1, 3, 5, 8),
  nu = c(0.01, 0.03, 0.05, 0.10)
)

grade_svc$n_principais <- vapply(seq_len(nrow(grade_svc)), function(i) {
  svc_fit(
    X_scaled,
    q = grade_svc$q[i],
    nu = grade_svc$nu[i],
    n_seg_pts = 6,
    min_cluster_size = 5
  )$n_clusters_principais
}, integer(1))

grade_svc

# Escolhe configuração com exatamente 2 clusters principais (ou >= 2 como alternativa)
idx_2 <- which(grade_svc$n_principais == 2)
idx_mult <- which(grade_svc$n_principais >= 2)
if (length(idx_2) > 0) {
  sel <- idx_2[1]
} else if (length(idx_mult) > 0) {
  sel <- idx_mult[1]
} else {
  sel <- nrow(grade_svc)
}

svc_mod <- svc_fit(
  X_scaled,
  q = grade_svc$q[sel],
  nu = grade_svc$nu[sel],
  n_seg_pts = 8,
  min_cluster_size = 5
)

df_moons$Cluster <- svc_mod$cluster

table(Cluster = svc_mod$cluster)
table(Cluster = svc_mod$cluster, Classe_Referencia = df_moons$y)
svc_mod$adj[1:8, 1:8]

# -----------------------------------------------------------------
# Gráficos para a apresentação
# -----------------------------------------------------------------

# 1. Clusters no espaço original 2D (com vetores de suporte)
sv_moons <- df_moons[svc_mod$sv_idx, ]

ggplot(df_moons, aes(x = x1, y = x2, color = Cluster)) +
  geom_point(size = 2.3, alpha = 0.85) +
  geom_point(data = sv_moons, aes(x = x1, y = x2), shape = 21, size = 3.8, stroke = 1, color = "black") +
  labs(
    title = "SVC - Make Moons",
    subtitle = paste0("q = ", svc_mod$q, " | nu = ", svc_mod$nu, " | Grupos (>=5): ", svc_mod$n_clusters_principais, " | Círculos = SV"),
    x = "x1",
    y = "x2",
    color = "Grupo"
  ) +
  theme_minimal()

# 2. Comparação externa: Cluster SVC vs. Classe de referência
df_comp <- as.data.frame(table(Cluster = svc_mod$cluster, Classe = df_moons$y))

ggplot(df_comp, aes(x = Cluster, y = Freq, fill = Classe)) +
  geom_col(position = "stack", width = 0.55) +
  geom_text(aes(label = Freq), position = position_stack(vjust = 0.5), color = "white", fontface = "bold", size = 4) +
  labs(
    title = "Classe de Referência por Grupo",
    subtitle = "Rótulos usados apenas após o agrupamento",
    x = "Grupo SVC",
    y = "Observações",
    fill = "Classe (ref.)"
  ) +
  theme_minimal()

# 3. Sensibilidade do número de clusters principais a q e nu
ggplot(grade_svc, aes(x = factor(q), y = factor(nu), fill = n_principais)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = n_principais), size = 4.5, fontface = "bold") +
  labs(
    title = "Grupos Principais por q e nu",
    x = "Largura do kernel RBF (q)",
    y = "Parâmetro nu",
    fill = "Grupos"
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())

# 4. Matriz de adjacência completa (200x200 ordenadas por grupo)
ordem <- order(svc_mod$cluster)
adj_ord <- svc_mod$adj[ordem, ordem]

df_adj <- expand.grid(
  i = seq_len(nrow(adj_ord)),
  j = seq_len(ncol(adj_ord))
)
df_adj$conectado <- factor(as.vector(adj_ord), levels = c(0, 1), labels = c("Não (0)", "Sim (1)"))

png("matriz_adjacencia_moons.png", width = 1000, height = 800, res = 150)
ggplot(df_adj, aes(x = j, y = i, fill = conectado)) +
  geom_tile() +
  scale_y_reverse() +
  scale_fill_manual(values = c("Não (0)" = "#f4f6f9", "Sim (1)" = "#2b6cb0")) +
  labs(
    title = "Matriz de Adjacência - Make Moons",
    subtitle = "1 = segmento entre pontos permanece dentro da esfera de raio R",
    x = "Observação j",
    y = "Observação i",
    fill = "Conexão"
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())
dev.off()

# 5. Tabela de amostra para o slide
amostra <- head(df_moons[, 1:3], 6)

png("print_dataset_moons.png", width = 900, height = 380, res = 150)
grid.table(amostra, rows = NULL)
dev.off()






