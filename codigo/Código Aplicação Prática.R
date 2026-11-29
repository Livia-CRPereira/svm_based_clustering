# ============================================================
# Código da parte de aplicação prática do seminário de SVC
# Guilherme Bueno de Andrade Motta
# Data de entrega: 02/12/2026
# ============================================================

library(ggplot2)
library(readr)
library(dplyr)
library(tidyr)

set.seed(42)

# -----------------------------------------------------------------
# Importando o dataset (primeiro como csv para ter salvo no git)
# -----------------------------------------------------------------

library(mlbench)
data(BreastCancer)

bc <- na.omit(BreastCancer[, -1])
X_num <- as.data.frame(lapply(bc[, 1:9], function(col) as.numeric(as.character(col))))
df_bc <- data.frame(X_num, Class = bc$Class)

write.csv(df_bc, "breast_cancer.csv", row.names = FALSE)

# -----------------------------------------------------------------
# Gráficos e análises pertinentes sobre o dataset
# -----------------------------------------------------------------

#Gráfico de dispersão

library(ggplot2)

bc <- read.csv("/home/guilherme-bueno/Área de trabalho/6 período/Estatística Multivariada/Seminário SVC/breast_cancer.csv")
bc$Class <- as.factor(bc$Class)

ggplot(bc, aes(x = Cell.size, y = Cell.shape, color = Class)) +
  geom_jitter(width = 0.2, height = 0.2, alpha = 0.65, size = 2) +
  labs(title = "Dispersão - Breast Cancer", x = "Cell.size", y = "Cell.shape", color = "Classe") +
  theme_minimal()

x_scaled <- as.data.frame(scale(bc[, 1:9]))
x_scaled$Class <- bc$Class

ggplot(x_scaled, aes(x = Cell.size, y = Cell.shape, color = Class)) +
  geom_jitter(width = 0.1, height = 0.1, alpha = 0.65, size = 2) +
  labs(title = "Dispersão padronizada - Breast Cancer", x = "Cell.size (padronizado)", y = "Cell.shape (padronizado)", color = "Classe") +
  theme_minimal()

#Fronteira de decisão

library(e1071)

pca <- prcomp(bc[, 1:9], center = TRUE, scale. = TRUE)
df_pca <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], Class = bc$Class)

plot_svm_pca <- function(modelo, dados, titulo) {
  grid <- expand.grid(
    PC1 = seq(min(dados$PC1) - 0.5, max(dados$PC1) + 0.5, length.out = 160),
    PC2 = seq(min(dados$PC2) - 0.5, max(dados$PC2) + 0.5, length.out = 160)
  )
  grid$pred <- predict(modelo, newdata = grid)
  sv <- dados[modelo$index, ]
  
  ggplot() +
    geom_tile(data = grid, aes(x = PC1, y = PC2, fill = pred), alpha = 0.3) +
    geom_point(data = dados, aes(x = PC1, y = PC2, color = Class), size = 2, alpha = 0.8) +
    geom_point(data = sv, aes(x = PC1, y = PC2), shape = 21, size = 3.5, stroke = 0.9, color = "black") +
    labs(title = titulo, subtitle = "Círculos pretos = vetores de suporte", x = "PC1", y = "PC2", fill = "Predição") +
    theme_minimal()
}

m_lin <- svm(Class ~ PC1 + PC2, data = df_pca, kernel = "linear", cost = 1)
m_rbf <- svm(Class ~ PC1 + PC2, data = df_pca, kernel = "radial", cost = 1, gamma = 0.5)

plot_svm_pca(m_lin, df_pca, "SVC Linear no PCA (Breast Cancer)")
plot_svm_pca(m_rbf, df_pca, "SVC RBF no PCA (Breast Cancer)")

#Grade de cost(C) e gamma(y) no plano PCA

grid <- expand.grid(
  PC1 = seq(min(df_pca$PC1) - 0.5, max(df_pca$PC1) + 0.5, length.out = 100),
  PC2 = seq(min(df_pca$PC2) - 0.5, max(df_pca$PC2) + 0.5, length.out = 100)
)

configs <- expand.grid(cost = c(0.1, 1, 20), gamma = c(0.1, 0.5, 3))
painel <- do.call(rbind, lapply(seq_len(nrow(configs)), function(i) {
  c_val <- configs$cost[i]
  g_val <- configs$gamma[i]
  mod <- svm(Class ~ PC1 + PC2, data = df_pca, kernel = "radial", cost = c_val, gamma = g_val)
  g <- grid
  g$pred <- predict(mod, newdata = g)
  g$cost_lbl <- paste0("C = ", c_val)
  g$gamma_lbl <- paste0("gamma = ", g_val)
  g
}))

ggplot(painel, aes(x = PC1, y = PC2)) +
  geom_tile(aes(fill = pred), alpha = 0.35) +
  geom_point(data = df_pca, aes(color = Class), size = 1.3, alpha = 0.75) +
  facet_grid(gamma_lbl ~ cost_lbl) +
  labs(title = "Efeito de C e gamma (PCA) - Breast Cancer", x = "PC1", y = "PC2") +
  theme_minimal()

#Contorno da função de decisão e margens

mod <- svm(Class ~ PC1 + PC2, data = df_pca, kernel = "radial", cost = 1, gamma = 0.5, decision.values = TRUE)

grid <- expand.grid(
  PC1 = seq(min(df_pca$PC1) - 0.5, max(df_pca$PC1) + 0.5, length.out = 150),
  PC2 = seq(min(df_pca$PC2) - 0.5, max(df_pca$PC2) + 0.5, length.out = 150)
)

pred_grid <- predict(mod, newdata = grid, decision.values = TRUE)
grid$dec <- as.numeric(attr(pred_grid, "decision.values"))
sv <- df_pca[mod$index, ]

ggplot() +
  geom_contour_filled(data = grid, aes(x = PC1, y = PC2, z = dec), bins = 15, alpha = 0.65) +
  geom_contour(data = grid, aes(x = PC1, y = PC2, z = dec), breaks = c(-1, 1), color = "black", linewidth = 0.6, linetype = "dashed") +
  geom_contour(data = grid, aes(x = PC1, y = PC2, z = dec), breaks = 0, color = "black", linewidth = 1.1, linetype = "solid") +
  geom_point(data = df_pca, aes(x = PC1, y = PC2, color = Class), size = 1.8, alpha = 0.85) +
  geom_point(data = sv, aes(x = PC1, y = PC2), shape = 21, size = 3.2, stroke = 0.9, color = "white") +
  labs(
    title = "Função de decisão e margens (PCA) - Breast Cancer",
    subtitle = "Sólida: fronteira (0) | Tracejadas: margem (-1, +1) | Círculos brancos: vetores de suporte",
    x = "PC1",
    y = "PC2",
    fill = "f(x)"
  ) +
  theme_minimal()

#Erro de validação cruzada vs cost

ajuste <- tune.svm(
  Class ~ .,
  data = x_scaled,
  kernel = "radial",
  cost = 10^seq(-2, 2, by = 0.5),
  gamma = c(0.01, 0.05, 0.1, 0.5)
)

ggplot(ajuste$performances, aes(x = cost, y = error, color = factor(gamma), group = gamma)) +
  geom_line() +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(title = "Erro de validação cruzada por cost e gamma", x = "cost (escala log10)", y = "Erro de CV", color = "gamma") +
  theme_minimal()

# -----------------------------------------------------------------
# Rodando o SVC no dataset
# -----------------------------------------------------------------

# Divisão treino / teste (70% / 30%)
idx_treino <- sample(seq_len(nrow(df_bc)), size = floor(0.7 * nrow(df_bc)))
treino <- df_bc[idx_treino, ]
teste  <- df_bc[-idx_treino, ]

# Padronização ajustada apenas no treino
medias <- apply(treino[, 1:9], 2, mean)
dp     <- apply(treino[, 1:9], 2, sd)

X_treino <- as.data.frame(scale(treino[, 1:9], center = medias, scale = dp))
X_treino$Class <- treino$Class

X_teste <- as.data.frame(scale(teste[, 1:9], center = medias, scale = dp))
X_teste$Class <- teste$Class

# Modelo final (usando os melhores parâmetros encontrados no tune.svm ou valores fixos)
modelo_final <- svm(
  Class ~ .,
  data = X_treino,
  kernel = "radial",
  cost = ajuste$best.parameters$cost,
  gamma = ajuste$best.parameters$gamma
)

pred_teste <- predict(modelo_final, newdata = X_teste)
mat_conf <- table(Pred = pred_teste, Real = X_teste$Class)
acuracia <- sum(diag(mat_conf)) / sum(mat_conf)

# -----------------------------------------------------------------
# Plotando a Matriz de confusão e acurácia
# -----------------------------------------------------------------

#Matriz de confusão

df_cm <- as.data.frame(mat_conf)
df_cm$pct <- round(100 * df_cm$Freq / sum(df_cm$Freq), 1)
df_cm$label <- paste0(df_cm$Freq, "\n(", df_cm$pct, "%)")

acuracia <- sum(diag(mat_conf)) / sum(mat_conf)

ggplot(df_cm, aes(x = Real, y = Pred, fill = Freq)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = label), size = 4.5, fontface = "bold") +
  scale_fill_gradient(low = "#eef5fc", high = "#4a90e2") +
  labs(
    title = "Matriz de Confusão - SVC (Teste)",
    subtitle = paste0("Acurácia: ", round(acuracia * 100, 1), "% (", sum(diag(mat_conf)), "/", sum(mat_conf), ")"),
    x = "Classe Real",
    y = "Classe Predita",
    fill = "Casos"
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())

#Acertos e erros

df_res <- data.frame(
  Real = X_teste$Class,
  Pred = pred_teste
)

df_res$tipo <- with(df_res, ifelse(
  Real == "malignant" & Pred == "malignant", "Verdadeiro Positivo (Maligno)",
  ifelse(Real == "benign" & Pred == "benign", "Verdadeiro Negativo (Benigno)",
         ifelse(Real == "benign" & Pred == "malignant", "Falso Positivo", "Falso Negativo"))
))

ggplot(df_res, aes(x = Real, fill = tipo)) +
  geom_bar(position = "stack", width = 0.55) +
  geom_text(
    stat = "count",
    aes(label = after_stat(count)),
    position = position_stack(vjust = 0.5),
    color = "white",
    fontface = "bold",
    size = 4
  ) +
  labs(
    title = "Composição das Previsões por Classe Real",
    x = "Classe Real",
    y = "Quantidade de Observações",
    fill = "Resultado"
  ) +
  theme_minimal()