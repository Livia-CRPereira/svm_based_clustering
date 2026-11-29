library(kernlab)
library(mclust)   # adjustedRandIndex

# rodar a partir da raiz do repositório (as figuras são salvas em figuras/)
options(OutDec = ",")   # vírgula decimal nas saídas e gráficos
set.seed(42)
X  <- scale(iris[, 1:4], center = TRUE, scale = FALSE)   # só centrado, como em Ben-Hur et al. (2001)
pc <- prcomp(X)
Z  <- pc$x[, 1:2]
y  <- iris$Species
ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)                    # % da variância em cada PC

cores <- c(setosa = "#009E73", versicolor = "#D55E00", virginica = "#0072B2")
forma <- c(setosa = 16, versicolor = 17, virginica = 15)  # versão vazada = forma - 15
virg  <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")
xl <- paste0("PC1 (", virg(ve[1], 1), "%)")
yl <- paste0("PC2 (", virg(ve[2], 1), "%)")

# ==============================================================================
# SVC: esfera mínima (one-class SVM com kernel gaussiano) + rotulagem dos clusters
# ==============================================================================
componentes <- function(A) {                    # componentes conexas do grafo A
  lab <- integer(nrow(A)); k <- 0
  for (s in seq_len(nrow(A))) if (lab[s] == 0) {
    k <- k + 1; lab[s] <- k; fila <- s
    while (length(fila)) {
      novos <- which(A[fila[1], ] & lab == 0)
      lab[novos] <- k; fila <- c(fila[-1], novos)
    }
  }
  lab
}

svc <- function(X, q, p, m = 20) {
  f   <- ksvm(X, type = "one-svc", kernel = "rbfdot", kpar = list(sigma = q),
              nu = p, scaled = FALSE, tol = 1e-6)
  dec <- function(Y) as.numeric(kernelMatrix(rbfdot(sigma = q), Y, xmatrix(f)) %*% coef(f) - b(f))
  a   <- numeric(nrow(X)); a[SVindex(f)] <- unlist(alpha(f))
  bsv <- a > 1 - 1e-6                           # BSV: fica fora da esfera (outlier)
  ok  <- which(!bsv)
  pares <- t(combn(ok, 2))
  Y <- do.call(rbind, lapply((1:m) / (m + 1), function(t)
         (1 - t) * X[pares[, 1], , drop = FALSE] + t * X[pares[, 2], , drop = FALSE]))
  liga <- rowSums(matrix(dec(Y) < -1e-4, nrow(pares))) == 0   # segmento inteiro dentro da esfera
  A <- matrix(FALSE, nrow(X), nrow(X))
  A[pares[liga, , drop = FALSE]] <- TRUE
  cl <- integer(nrow(X))
  cl[ok] <- componentes((A | t(A))[ok, ok])
  if (any(bsv)) {                               # BSV vai para o cluster do vizinho mais próximo
    D <- as.matrix(dist(X))[bsv, ok, drop = FALSE]
    cl[bsv] <- cl[ok][apply(D, 1, which.min)]
  }
  list(cl = cl, k = max(cl), nSV = sum(a > 0 & !bsv), nBSV = sum(bsv), bsv = bsv, dec = dec)
}

especie <- function(cl) {                       # cada cluster recebe a espécie majoritária
  tb <- table(cl, y)
  factor(colnames(tb)[apply(tb, 1, which.max)][match(cl, rownames(tb))], levels(y))
}
erros <- function(cl) sum(especie(cl) != y)

# ==============================================================================
# TABELA (SLIDE 3): 2, 3 e 4 PCs com os parâmetros do artigo
# ==============================================================================
cfg <- data.frame(PCs = 2:4, q = c(6, 7, 9), p = c(0.6, 0.7, 0.75),
                  erros_artigo = c(2, 4, 14), nSV_artigo = c(18, 23, 34))
tab <- do.call(rbind, lapply(1:3, function(i) {
  Zd <- pc$x[, 1:cfg$PCs[i], drop = FALSE]
  s  <- svc(Zd, cfg$q[i], cfg$p[i])
  set.seed(42); km <- kmeans(Zd, 3, nstart = 20)
  cbind(cfg[i, ],
        SVC_clusters = s$k, SVC_erros = erros(s$cl), SVC_ARI = adjustedRandIndex(s$cl, y),
        nSV = s$nSV, nBSV = s$nBSV,
        KM_erros = erros(km$cluster), KM_ARI = adjustedRandIndex(km$cluster, y),
        SVC_seg = system.time(for (r in 1:5)  svc(Zd, cfg$q[i], cfg$p[i]))[[3]] / 5,
        KM_seg  = system.time(for (r in 1:50) kmeans(Zd, 3, nstart = 20))[[3]] / 50)
}))
print(tab, digits = 3, row.names = FALSE)

# ajuste principal: 2 PCs
s2 <- svc(Z, 6, 0.6)
set.seed(42); km <- kmeans(Z, 3, nstart = 20)
ari_km <- adjustedRandIndex(km$cluster, y)
print(table(SVC = s2$cl, y)); print(table(KMeans = km$cluster, y))

gx <- seq(min(Z[, 1]) - 0.5, max(Z[, 1]) + 0.5, length.out = 300)
gy <- seq(min(Z[, 2]) - 0.5, max(Z[, 2]) + 0.5, length.out = 200)
G  <- as.matrix(expand.grid(gx, gy))

pontos <- function(rot, vazado = FALSE) {      # cor e forma = rótulo; anel preto = erro
  e <- as.character(rot)
  points(Z, col = cores[e], pch = ifelse(vazado, forma[e] - 15, forma[e]))
  points(Z[rot != y, , drop = FALSE], pch = 1, cex = 2, lwd = 1.3)
}

# ==============================================================================
# IMAGEM 1 (SLIDE 1): o Iris nas 2 primeiras PCs
# ==============================================================================
png("figuras/slide1_iris.png", width = 1000, height = 650, res = 140)
par(mar = c(4.5, 4.5, 3, 1))
plot(Z, col = cores[as.character(y)], pch = forma[as.character(y)], xlab = xl, ylab = yl,
     main = "Iris nas 2 primeiras componentes principais", cex.main = 1.15)
legend("topright", levels(y), col = cores, pch = forma, bty = "n")
dev.off()

# ==============================================================================
# IMAGEM 2 (SLIDE 2): o que muda entre K-Means e SVC
# ==============================================================================
linhas <- rbind(
  c("Ideia",              "k centróides; cada ponto vai para o mais próximo", "menor esfera que engloba os dados no espaço do kernel"),
  c("O que escolher",     "k (nº de clusters)",                "q (escala do kernel) e p (fração de outliers)"),
  c("Nº de clusters",     "definido antes",                    "surge como consequência de q e p"),
  c("Formato dos grupos", "convexo (fronteiras retas)",        "qualquer formato (contornos da esfera)"),
  c("Outliers",           "todo ponto entra em algum grupo",   "pontos fora da esfera (BSVs)"),
  c("Solução",            "depende do sorteio inicial",        "única para q e p fixos"),
  c("Custo",              "baixo: ~ n · k por iteração",       "alto: otimização + teste de todos os pares"))
nl <- nrow(linhas)
xs <- c(0, 0.175, 0.545)                        # início de cada coluna

png("figuras/slide2_iris_kmeans_x_svc.png", width = 1600, height = 640, res = 140)
par(mar = c(0, 0, 0, 0))
plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, nl + 1), xaxs = "i", yaxs = "i")
rect(0, nl, 1, nl + 1, col = "#1F4E79", border = NA)
text(xs[2:3] + 0.012, nl + 0.5, c("K-Means", "SVC"), adj = 0, col = "white", font = 2, cex = 1.15)
for (i in seq_len(nl)) {
  yc <- nl - i + 0.5
  if (i %% 2 == 0) rect(0, yc - 0.5, 1, yc + 0.5, col = "#F1F5F9", border = NA)
  text(xs[1] + 0.012, yc, linhas[i, 1], adj = 0, font = 2, col = "#1F4E79")
  text(xs[2:3] + 0.012, yc, linhas[i, 2:3], adj = 0, col = "#0F172A")
}
dev.off()

# ==============================================================================
# IMAGEM 3 (SLIDE 3): espécies reais x K-Means x SVC
# ==============================================================================
titulo <- function(principal, sub) {
  title(principal, line = 1.8, cex.main = 1.15)
  mtext(sub, side = 3, line = 0.5, cex = 0.8)
}

png("figuras/slide3_iris_kmeans_svc.png", width = 1500, height = 580, res = 140)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 4, 1), oma = c(2.2, 0, 0, 0))

plot(Z, type = "n", xlab = xl, ylab = yl)
titulo("Espécies reais", "rótulos usados só para avaliar")
pontos(y)

plot(Z, type = "n", xlab = xl, ylab = yl)
titulo("K-Means (k = 3)", paste0(erros(km$cluster), " erros  ·  ARI = ", virg(ari_km)))
esp_k <- sapply(1:3, function(k) names(which.max(table(y[km$cluster == k]))))
reg   <- max.col(-sapply(1:3, function(k) colSums((t(G) - km$centers[k, ])^2)))
image(gx, gy, matrix(reg, length(gx)), col = adjustcolor(cores[esp_k], 0.15), add = TRUE, useRaster = TRUE)
pontos(especie(km$cluster))
points(km$centers, pch = 4, cex = 2.2, lwd = 3)

plot(Z, type = "n", xlab = xl, ylab = yl)
titulo("SVC (q = 6, p = 0,6)",
       paste0(s2$k, " clusters  ·  ", erros(s2$cl), " erros  ·  ARI = ", virg(adjustedRandIndex(s2$cl, y))))
dg <- matrix(s2$dec(G), length(gx))
image(gx, gy, (dg >= 0) + 0, col = c(NA, "gray90"), add = TRUE, useRaster = TRUE)
contour(gx, gy, dg, levels = 0, drawlabels = FALSE, add = TRUE, lwd = 1.5)
pontos(especie(s2$cl), vazado = s2$bsv)

par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
leg <- c(levels(y), "BSV: fora da esfera", "erro", "centróide", "fronteira do SVC")
legend("bottom", leg, col = c(cores, "gray30", "black", "black", "black"), pch = c(forma, 1, 1, 4, NA),
       pt.cex = c(1, 1, 1, 1, 1.6, 1.6, NA), lty = c(rep(NA, 6), 1), lwd = c(rep(1, 5), 3, 1.5),
       text.width = strwidth(leg, cex = 0.95) + 0.025, horiz = TRUE, bty = "n", cex = 0.95)
dev.off()

# ==============================================================================
# IMAGEM 4 (SLIDE 4): como o nº de clusters do SVC surge conforme q cresce
# ==============================================================================
qs <- c(0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5,
        5, 5.5, 6, 6.5, 7, 7.5, 8, 9, 10, 12, 15)
ps <- c(0.001, 0.6)
var_q <- do.call(rbind, lapply(ps, function(p) do.call(rbind, lapply(qs, function(q) {
  s <- svc(Z, q, p)
  data.frame(p = p, q = q, k = s$k, ARI = adjustedRandIndex(s$cl, y), nSV = s$nSV, nBSV = s$nBSV)
}))))
print(var_q, digits = 3, row.names = FALSE)

cor_p <- c("#64748b", "#1d4ed8"); lty_p <- c(2, 1); pch_p <- c(16, 17)
leg_p <- c("p ≈ 0 (sem outliers)", "p = 0,6 (até 60% de outliers)")
eixo_q <- function() {
  m <- c(0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10)
  axis(1, at = m, labels = sapply(m, format))
}

png("figuras/slide4_iris_svc_q.png", width = 1400, height = 540, res = 140)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))

plot(NA, xlim = range(qs), ylim = c(1, max(var_q$k)), log = "x", xaxt = "n", xlab = "q (escala do kernel)",
     ylab = "nº de clusters", main = "Nº de clusters conforme q aumenta", cex.main = 1.1)
eixo_q()
abline(h = 3, lty = 3, col = "gray50")
text(0.02, 3, "3 espécies", adj = c(0, -0.5), cex = 0.8, col = "gray30")
abline(v = 6, col = "gray85")
text(6, 1, "q do artigo", adj = c(1.08, -0.3), cex = 0.75, col = "gray40")
for (i in 1:2) {
  s <- var_q[var_q$p == ps[i], ]
  lines(s$q, s$k, type = "s", col = cor_p[i], lty = lty_p[i], lwd = 2)
  points(s$q, s$k, col = cor_p[i], pch = pch_p[i], cex = 0.8)
}
legend("topleft", leg_p, col = cor_p, lty = lty_p, pch = pch_p, lwd = 2, bty = "n", cex = 0.9)

plot(NA, xlim = range(qs), ylim = c(0, 1), log = "x", xaxt = "n", xlab = "q (escala do kernel)",
     ylab = "ARI", main = "Concordância com as espécies (ARI)", cex.main = 1.1)
eixo_q()
abline(v = 6, col = "gray85")
text(6, 0, "q do artigo", adj = c(1.08, -0.3), cex = 0.75, col = "gray40")
abline(h = ari_km, col = "#b91c1c", lty = 2, lwd = 2)
text(0.02, ari_km, paste0("K-Means, k = 3 (", virg(ari_km), ")"), adj = c(0, -0.5), cex = 0.8)
for (i in 1:2) {
  s <- var_q[var_q$p == ps[i], ]
  lines(s$q, s$ARI, type = "b", col = cor_p[i], lty = lty_p[i], pch = pch_p[i], lwd = 2, cex = 0.8)
}
dev.off()

# ==============================================================================
# IMAGEM 5 (SLIDE 5): sensibilidade aos parâmetros de cada método
# ==============================================================================
qg <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12)
pg <- (1:8) / 10
grade <- outer(qg, pg, Vectorize(function(q, p) adjustedRandIndex(svc(Z, q, p)$cl, y)))
dimnames(grade) <- list(q = qg, p = pg)
print(round(grade, 2))

ks <- 2:6
set.seed(42)
km1  <- sapply(ks, function(k) replicate(100, adjustedRandIndex(kmeans(Z, k, nstart = 1)$cluster, y)))
km20 <- sapply(ks, function(k) { set.seed(42); adjustedRandIndex(kmeans(Z, k, nstart = 20)$cluster, y) })
preso <- mean(km1[, ks == 3] < km20[ks == 3] - 0.01)    # k = 3: fração presa em mínimo local
cat("K-Means k = 3, nstart = 1: fração em mínimo local =", preso, " ARI =", min(km1[, ks == 3]), "\n")

png("figuras/slide5_iris_sensibilidade.png", width = 1400, height = 580, res = 140)
par(mfrow = c(1, 2), mar = c(4.5, 4.8, 4, 1))

image(seq_along(qg), seq_along(pg), grade, col = hcl.colors(10, "Blues 3", rev = TRUE),
      breaks = seq(0, 1, by = 0.1), xaxt = "n", yaxt = "n", xlab = "q (escala do kernel)",
      ylab = "p (fração máx. de outliers)")
titulo("SVC: ARI para cada par (q, p)",
       paste0("supera o K-Means em ", sum(grade > ari_km), " de ", length(grade),
              " pares  ·  contorno vermelho: (q, p) do artigo"))
axis(1, at = seq_along(qg), labels = qg)
axis(2, at = seq_along(pg), labels = virg(pg, 1), las = 1)
text(expand.grid(seq_along(qg), seq_along(pg)), labels = virg(grade), cex = 0.62,
     col = ifelse(grade > 0.65, "white", "gray20"))
rect(which(qg == 6) - 0.5, which(pg == 0.6) - 0.5, which(qg == 6) + 0.5, which(pg == 0.6) + 0.5,
     border = "#b91c1c", lwd = 2.5)

plot(NA, xlim = c(1.6, 6.4), ylim = c(0, 1), xaxt = "n", xlab = "k (nº de clusters pedido)", ylab = "ARI")
titulo("K-Means: ARI para cada k",
       paste0("k = 3 com 1 início: ", round(100 * preso), "% caem em mínimo local (ARI = ",
              virg(min(km1[, ks == 3])), ")"))
axis(1, at = ks)
for (j in seq_along(ks)) {                      # área do círculo ~ frequência do resultado
  v <- round(km1[, j], 3); u <- unique(v)
  points(rep(ks[j], length(u)), u, cex = 0.6 + 2.4 * sqrt(sapply(u, function(a) mean(v == a))),
         col = adjustcolor("#64748b", 0.8), lwd = 1.5)
}
lines(ks, km20, type = "b", col = "#b91c1c", pch = 16, lwd = 2)
legend("bottomright", c("1 início aleatório (100 repetições)", "melhor de 20 inícios (nstart = 20)"),
       col = c("#64748b", "#b91c1c"), pch = c(1, 16), lty = c(NA, 1), lwd = c(1.5, 2),
       pt.cex = c(1.6, 1), bty = "n", cex = 0.85)
dev.off()
