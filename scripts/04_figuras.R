# ==============================================================================
# 3gen-Simpson-Seq · Grupo 6 · Paso 5: visualización (figuras del póster)
# Genera, solo con R base:
#   figures/fig1_tabla_persona_gen.png         tabla de expresión por persona y gen
#   figures/fig2_volcano_robustez.png          volcano (DESeq2) y robustez en 5 variantes
#   figures/fig3_ruta_leptina_melanocortina.png ruta leptina–melanocortina coloreada por log2FC
#   figures/figS1_calidad_pca_salmon_kallisto.png suplementaria: calidad, PCA y Salmon frente a kallisto
#
# Uso en RStudio (después de 01_calidad_en_R.R y 02_expresion_diferencial.R):
#   setwd("C:/Users/<tu_usuario>/Downloads/3gen-simpson-seq")
#   source("scripts/04_figuras.R")
# ==============================================================================
R_ <- "results"; F_ <- "figures"; dir.create(F_, showWarnings = FALSE)
norm <- read.csv(file.path(R_, "conteos_normalizados_DESeq2.csv"), row.names = 1, check.names = FALSE)
comp <- read.csv(file.path(R_, "comparativa_DESeq2_edgeR.csv")); rownames(comp) <- comp$gene
sens <- read.csv(file.path(R_, "sensibilidad_variantes.csv")); rownames(sens) <- sens$gene

genes    <- c("LEPR", "SH2B1", "POMC", "PCSK1", "LEP", "MC4R", "BDNF", "NTRK2", "CADM2")
personas <- c("AbrahamSimpson", "HomerSimpson", "BartSimpson", "LisaSimpson", "MaggieSimpson")
etiqueta <- c("Abraham", "Homer", "Bart", "Lisa", "Maggie")
rojo <- "#b2182b"; azul <- "#2166ac"; gris <- "#555555"

# Escala de color divergente, centrada en 0 y limitada a [-2, 2]
paleta <- colorRampPalette(c(azul, "#f7f7f7", rojo))(201)
color_de <- function(v) paleta[round((pmin(pmax(v, -2), 2) + 2) / 4 * 200) + 1]
num <- function(v) sub("-", "\u2212", sub(".", ",", sprintf("%+.2f", v), fixed = TRUE), fixed = TRUE)
abrir <- function(archivo, ancho, alto) {
  png(file.path(F_, archivo), width = ancho, height = alto, units = "in", res = 400,
      pointsize = 14, type = "cairo")
}
barra_color <- function(x0, x1, y0, y1, titulo, y_titulo, cex_t) {
  xs <- seq(x0, x1, length.out = 202)
  rect(xs[-202], y0, xs[-1], y1, col = paleta, border = NA)
  rect(x0, y0, x1, y1, border = "#333333")
  for (v in -2:2) {
    x <- x0 + (v + 2) / 4 * (x1 - x0)
    segments(x, y0, x, y0 - 0.5)
    text(x, y0 - 0.7, sub("-", "\u2212", v), adj = c(0.5, 1), cex = 0.93)
  }
  text((x0 + x1) / 2, y_titulo, titulo, adj = c(0.5, 0), cex = cex_t)
}

# ---- Figura 1: tabla de expresión por persona y gen --------------------------
M <- t(as.matrix(norm[genes, personas]))                       # personas x genes
L <- log2(sweep(M, 2, colMeans(M[3:5, ]), "/"))                # frente a la media de Normopeso
abrir("fig1_tabla_persona_gen.png", 15.3, 3.3)
par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 153), c(0, 33), xaxs = "i", yaxs = "i")
text(1, 31.5, "Tabla de expresión por persona y gen: 9 genes con padj < 0,05 en DESeq2 y edgeR",
     adj = c(0, 1), cex = 18 / 14)
x0 <- 38; w <- 9.8; ytop <- 21; h <- 3.6
for (i in 1:5) for (j in 1:9) {
  xa <- x0 + (j - 1) * w; ya <- ytop - i * h
  rect(xa, ya, xa + w, ya + h, col = color_de(L[i, j]), border = NA)
  text(xa + w / 2, ya + h / 2, sprintf("%.0f", M[i, j]), cex = 16 / 14,
       col = if (abs(L[i, j]) > 1.3) "white" else "black")
}
for (j in 1:9) text(x0 + (j - 0.5) * w, ytop + 1.1, genes[j], font = 3, adj = c(0.5, 0), cex = 17 / 14)
for (i in 1:5) text(x0 - 1.5, ytop - (i - 0.5) * h, etiqueta[i], adj = c(1, 0.5), cex = 17 / 14)
segments(x0, ytop - 2 * h, x0 + 9 * w, ytop - 2 * h, lwd = 2.5)
segments(x0 + 4 * w, ytop - 5 * h, x0 + 4 * w, ytop, lwd = 2.5)
segments(25.5, ytop - 0.2, 25.5, ytop - 2 * h + 0.2, col = "#d95f02", lwd = 6, lend = 1)
segments(25.5, ytop - 2 * h - 0.2, 25.5, ytop - 5 * h + 0.2, col = "#1b9e77", lwd = 6, lend = 1)
text(24, ytop - h, "Obeso 1", adj = c(1, 0.5), font = 2, col = "#d95f02", cex = 17 / 14)
text(24, ytop - 3.5 * h, "Normopeso", adj = c(1, 0.5), font = 2, col = "#1b9e77", cex = 17 / 14)
text(x0 + 2 * w, ytop + 4.6, "Suben en Obeso 1", font = 2, col = rojo, adj = c(0.5, 0), cex = 17 / 14)
text(x0 + 6.5 * w, ytop + 4.6, "Bajan en Obeso 1", font = 2, col = azul, adj = c(0.5, 0), cex = 17 / 14)
barra_color(130, 150, 15.5, 17.5, "log\u2082(conteo / media\nde Normopeso)", 18.6, 16 / 14)
text(130, 10.5, "Celda: conteo\nnormalizado (DESeq2)\nn = 2 frente a 3", adj = c(0, 1), cex = 16 / 14)
dev.off()

# ---- Figura 2: volcano (DESeq2) y robustez en 5 variantes ---------------------
x <- comp$log2FC_DESeq2; y <- -log10(comp$padj_DESeq2)
deg <- comp$DEG_DESeq2 & comp$DEG_edgeR
abrir("fig2_volcano_robustez.png", 7.3, 4.15)
par(fig = c(0, 0.6, 0, 1), mar = c(3.4, 3.6, 2.4, 0.6), mgp = c(2.1, 0.6, 0), las = 1, bty = "l", cex = 0.93)
plot(NA, xlim = c(-2.4, 2.4), ylim = c(-0.6, 10.5), xlab = "log\u2082FC (Obeso 1 / Normopeso)",
     ylab = "\u2212log\u2081\u2080 padj (DESeq2)")
abline(h = -log10(0.05), col = "#888888", lty = 2); abline(v = c(-1, 1), col = "#888888", lty = 3)
text(2.35, -log10(0.05) + 0.35, "padj = 0,05", adj = c(1, 0), col = gris, cex = 0.85)
points(x[!deg], y[!deg], pch = 21, bg = "white", col = "#8a8a8a", cex = 1.1)
points(x[deg & x > 0], y[deg & x > 0], pch = 24, bg = rojo, col = rojo, cex = 1.2)
points(x[deg & x < 0], y[deg & x < 0], pch = 25, bg = azul, col = azul, cex = 1.2)
p <- function(g) c(comp[g, "log2FC_DESeq2"], -log10(comp[g, "padj_DESeq2"]))
etiq <- function(g, tx, ty, lab, adj) {
  segments(p(g)[1], p(g)[2], tx, ty, col = gris, lwd = 0.8)
  text(tx, ty, lab, adj = adj, font = 3, cex = 0.9)
}
etiq("LEPR", 1.15, p("LEPR")[2], "LEPR", c(1.05, 0.5))
etiq("MC4R", p("MC4R")[1], 2.75, "MC4R", c(0.5, 1))
etiq("POMC", 1.15, 5.4, "SH2B1\nPOMC\nPCSK1", c(0, 0.5))
etiq("LEP", -0.8, 6.3, "LEP, CADM2,\nNTRK2, BDNF", c(0.5, 0))
text(0.28, 0, "28 genes sin cambio", adj = c(0, 0.5), col = gris, cex = 0.85)
title("Volcano (DESeq2)", adj = 0, font.main = 1, cex.main = 1.1, line = 0.8)
mtext("a", side = 3, adj = -0.2, line = 0.8, font = 2, cex = 1.1)
cols  <- c("DESeq2_principal", "edgeR_QL", "edgeR_exacto", "DESeq2_kallisto", "DESeq2_tximport_longitud")
orden <- c("LEPR", "MC4R", "SH2B1", "POMC", "PCSK1", "LEP", "BDNF", "NTRK2", "CADM2")
par(fig = c(0.62, 1, 0, 1), mar = c(5.2, 4.2, 4.2, 0.5), new = TRUE)
plot.new(); plot.window(c(-0.6, 4.6), c(8.6, -0.6))
for (i in seq_along(orden)) for (j in seq_along(cols))
  points(j - 1, i - 1, pch = 21, cex = 1.5, col = "#333333",
         bg = if (isTRUE(as.logical(sens[orden[i], cols[j]]))) "#333333" else "white")
segments(-0.4, 1.5, 4.4, 1.5, col = "#888888")
text(-0.7, 0:8, orden, adj = c(1, 0.5), font = 3, xpd = NA, cex = 0.9)
text(0:4, 9.3, c("DESeq2", "edgeR QL", "edgeR exacto", "kallisto", "Longitud"),
     srt = 50, adj = c(1, 0.5), xpd = NA, cex = 0.9)
text(-2.6, -2.6, "Robustez en 5 variantes", adj = c(0, 0), xpd = NA, cex = 1.1)
text(-2.6, -1.4, "\u25cf padj < 0,05   \u25cb no", adj = c(0, 0), xpd = NA, cex = 0.9)
mtext("b", side = 3, adj = -0.55, line = 2.75, font = 2, cex = 1.1)
dev.off()

# ---- Figura 3: ruta leptina–melanocortina coloreada por log2FC ---------------
fc <- setNames(comp$log2FC_DESeq2, comp$gene)
caja <- function(xc, yc, relleno, borde, lty = 1, w = 10.5, h = 5.6, r = 1) {
  a <- seq(0, pi / 2, length.out = 8)
  x1 <- xc - w / 2; x2 <- xc + w / 2; y1 <- yc - h / 2; y2 <- yc + h / 2
  polygon(c(x2 - r + r * cos(a), x1 + r - r * sin(a), x1 + r - r * cos(a), x2 - r + r * sin(a)),
          c(y2 - r + r * sin(a), y2 - r + r * cos(a), y1 + r - r * sin(a), y1 + r - r * cos(a)),
          col = relleno, border = borde, lty = lty, lwd = 1.4)
}
gen <- function(xc, yc, g) {
  v <- fc[[g]]; tinta <- if (abs(v) > 1.3) "white" else "black"
  caja(xc, yc, color_de(v), "#333333")
  text(xc, yc + 1.0, g, font = 4, col = tinta)
  text(xc, yc - 1.4, paste(if (v > 0) "\u2191" else "\u2193", num(v)), col = tinta, cex = 13 / 14)
}
nodo <- function(xc, yc, txt) { caja(xc, yc, "white", "#777777", lty = 2); text(xc, yc, txt, cex = 13 / 14) }
flecha <- function(x0, y0, x1, y1) arrows(x0, y0, x1, y1, length = 0.08, angle = 22, lwd = 1.6, col = "#333333")
nota <- function(x, y, txt, adj = c(0.5, 0)) text(x, y, txt, adj = adj, col = "#444444", cex = 13 / 14)

abrir("fig3_ruta_leptina_melanocortina.png", 7.3, 4.15)
par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 73), c(0, 41.5), xaxs = "i", yaxs = "i")
text(1, 40.3, "Ruta leptina–melanocortina: sube hasta POMC, cae en MC4R", adj = c(0, 1), cex = 16 / 14)
gen(7, 28, "LEP"); gen(22, 28, "LEPR"); gen(37, 28, "POMC"); gen(52, 28, "MC4R"); nodo(66.3, 28, "Saciedad")
flecha(12.6, 28, 16.4, 28); flecha(27.6, 28, 31.4, 28); flecha(42.6, 28, 46.4, 28); flecha(57.6, 28, 60.6, 28)
segments(44.5, 27.3, 47.2, 22.6, col = "#777777", lwd = 0.8); nota(47.5, 22.6, "\u03b1-MSH", c(0, 0.5))
nota(7, 32.4, "adipocito"); nota(29.5, 32.4, "neurona POMC (hipotálamo)"); nota(52, 32.4, "neurona diana")
gen(22, 18, "SH2B1"); flecha(22, 21.1, 22, 24.9); nota(23, 22.4, "amplifica", c(0, 0.5))
gen(37, 18, "PCSK1"); flecha(37, 21.1, 37, 24.9); nota(38, 22.4, "procesa", c(0, 0.5))
gen(7, 6, "BDNF"); gen(22, 6, "NTRK2"); flecha(12.6, 6, 16.4, 6); nodo(37, 6, "Saciedad"); flecha(27.6, 6, 31.4, 6)
nota(14.5, 10.4, "vía BDNF–TrkB")
gen(54, 6, "CADM2"); nota(54, 10.4, "adhesión sináptica (GWAS IMC)")
barra_color(45.3, 69.4, 14.6, 16.1, "log\u2082FC Obeso 1 / Normopeso", 17.1, 13 / 14)
dev.off()
# ---- Figura suplementaria S1: calidad, PCA y Salmon frente a kallisto --------
naranja <- "#d95f02"; verde <- "#1b9e77"
col_cond <- c(naranja, naranja, verde, verde, verde)          # Abraham, Homer | Bart, Lisa, Maggie
qc <- read.csv(file.path(R_, "qc_R", "calidad_por_archivo.csv"))
q1 <- qc$pct_Q30[match(paste0(personas, "_R1.fastq.gz"), qc$archivo)]
q2 <- qc$pct_Q30[match(paste0(personas, "_R2.fastq.gz"), qc$archivo)]
lg <- log2(as.matrix(norm[, personas]) + 1)                    # 37 genes x 5 personas
pca <- prcomp(t(lg)); var_pc <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
cs <- as.matrix(read.csv(file.path(R_, "matriz_conteos_gen_salmon.csv"), row.names = 1)[, personas])
ck <- as.matrix(read.csv(file.path(R_, "matriz_conteos_gen_kallisto.csv"), row.names = 1)[rownames(cs), personas])
r_sk <- cor(as.vector(cs), as.vector(ck))
coma <- function(v, d = 1) sub(".", ",", formatC(v, format = "f", digits = d), fixed = TRUE)

abrir("figS1_calidad_pca_salmon_kallisto.png", 7.2, 2.8)
par(mfrow = c(1, 3), mar = c(4.2, 3.9, 2.6, 0.8), oma = c(0, 0, 1.6, 0), mgp = c(2.4, 0.6, 0),
    las = 1, bty = "l", cex = 0.72)
# a) calidad
plot(NA, xlim = c(0.5, 5.5), ylim = c(93, 95.2), xaxt = "n", xlab = "", ylab = "Bases \u2265 Q30 (%)")
axis(1, 1:5, etiqueta, las = 2)
points(1:5 - 0.12, q1, pch = 21, bg = col_cond, col = col_cond, cex = 1.3)
points(1:5 + 0.12, q2, pch = 21, bg = "white", col = col_cond, cex = 1.3, lwd = 1.5)
legend("bottomleft", c("R1", "R2"), pch = 21, pt.bg = c("#555555", "white"), col = "#555555",
       bty = "n", cex = 0.95, horiz = TRUE)
title("Calidad (Q30)", adj = 0, font.main = 1, line = 0.8); mtext("a", 3, line = 0.8, adj = -0.3, font = 2)
# b) PCA
plot(pca$x[, 1], pca$x[, 2], pch = 19, col = col_cond, cex = 1.5, xaxt = "n", yaxt = "n",
     xlab = paste0("PC1 (", coma(var_pc[1]), " %)"), ylab = paste0("PC2 (", coma(var_pc[2]), " %)"),
     xlim = range(pca$x[, 1]) + c(-0.5, 0.5) * diff(range(pca$x[, 1])),
     ylim = range(pca$x[, 2]) + c(-0.6, 0.6) * diff(range(pca$x[, 2])))
text(pca$x[1, 1], pca$x[1, 2], "Abraham = Homer", pos = 3, cex = 0.95, xpd = NA)
text(pca$x[3, 1], pca$x[3, 2], "Bart = Maggie", pos = 1, cex = 0.95, xpd = NA)
text(pca$x[4, 1], pca$x[4, 2], "Lisa", pos = 2, cex = 0.95)
title("PCA", adj = 0, font.main = 1, line = 0.8); mtext("b", 3, line = 0.8, adj = -0.3, font = 2)
# c) Salmon frente a kallisto
lim <- range(c(cs, ck))
plot(cs, ck, pch = 19, col = adjustcolor(rep(col_cond, each = nrow(cs)), 0.7), cex = 0.9,
     xlim = lim, ylim = lim, xlab = "Conteos por gen, Salmon", ylab = "Conteos por gen, kallisto")
abline(0, 1, lty = 2, col = "#888888")
text(lim[1], lim[2], paste0("r = ", coma(r_sk, 3)), adj = c(0, 1), cex = 0.95)
title("Salmon frente a kallisto", adj = 0, font.main = 1, line = 0.8, cex.main = 0.95); mtext("c", 3, line = 0.8, adj = -0.3, font = 2)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("top", c("Obeso 1", "Normopeso"), pch = 19, col = c(naranja, verde), horiz = TRUE, bty = "n", cex = 0.85)
dev.off()
cat("PC1:", var_pc[1], "% | Salmon vs kallisto r =", round(r_sk, 4), "\n")
cat("Figuras guardadas en", F_, "\n")

