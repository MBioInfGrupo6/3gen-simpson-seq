# ==============================================================================
# 3gen-Simpson-Seq · Grupo 6 · Obeso 1 frente a Normopeso
# Expresión diferencial por DOS VÍAS (DESeq2 y edgeR) a partir de Salmon
#
# Diseño: variable "condition" con dos niveles, Normopeso (referencia) y Obeso1.
# La matriz de conteos se construye con Salmon + tximport (transcritos -> gen).
# Premisa: los FASTQ son ficticios, generados in silico.


# 1. Configuración inicial
# BiocManager::install(c("tximport", "DESeq2", "edgeR"))
suppressPackageStartupMessages({
  library(tximport); library(DESeq2); library(edgeR)
})
raiz <- if (exists("raiz")) raiz else "."
out  <- file.path(raiz, "results"); dir.create(out, showWarnings = FALSE)
muestras <- c("AbrahamSimpson", "HomerSimpson", "BartSimpson", "LisaSimpson", "MaggieSimpson")

# 2. Datos: metadatos (Design.csv) y cuantificación de Salmon
design_csv <- read.csv(file.path(raiz, "data", "Design.csv"))
metadata <- design_csv[design_csv$Sample %in% muestras, ]
rownames(metadata) <- metadata$Sample
# Quitamos barras y espacios del nombre de la condición (como en el script de clase)
metadata$condition <- ifelse(grepl("Obeso1", metadata$Condition), "Obeso1", "Normopeso")
# Lote = 1 viene en Design.csv (indicación del profesor: todas del mismo lote)
if (!"Lote" %in% names(metadata)) metadata$Lote <- 1
metadata <- metadata[muestras, c("condition", "Edad", "Sexo", "Lote")]
# levels: el primero es la referencia (control)
metadata$condition <- factor(metadata$condition, levels = c("Normopeso", "Obeso1"))
print(metadata)
write.csv(metadata, file.path(out, "metadatos_grupo6.csv"))

# Transcritos -> gen: los transcritos de cada gen se suman (tximport)
tx2gene <- read.delim(file.path(raiz, "ref", "Transcrito_a_Gen.tsv"), header = FALSE,
                      col.names = c("TXNAME", "GENEID"))
tx2gene <- tx2gene[tx2gene$TXNAME != "", ]
f_salmon <- setNames(file.path(out, "salmon", muestras, "quant.sf"), muestras)
txi <- tximport(f_salmon, type = "salmon", tx2gene = tx2gene)
counts <- round(txi$counts)
write.csv(counts, file.path(out, "matriz_conteos_gen_salmon.csv"))

# Validación (obligatoria): misma agregación con kallisto
f_kal <- setNames(file.path(out, "kallisto", muestras, "abundance.tsv"), muestras)
if (!all(file.exists(f_kal)))
  stop("Faltan resultados de kallisto: ", paste(f_kal[!file.exists(f_kal)], collapse = ", "),
       "\nEjecuta 'Kallisto quant' en Galaxy y guarda cada tabla como results/kallisto/<persona>/abundance.tsv")
txi_k <- tximport(f_kal, type = "kallisto", tx2gene = tx2gene)
counts_k <- round(txi_k$counts)[rownames(counts), ]
write.csv(counts_k, file.path(out, "matriz_conteos_gen_kallisto.csv"))
cat("Salmon vs kallisto, correlación de conteos por gen:",
    round(cor(as.vector(counts), as.vector(counts_k)), 4),
    "| diferencia absoluta máxima:", max(abs(counts - counts_k)), "conteos\n")

# 3. Exploración descriptiva
cat("Genes en la matriz:", nrow(counts), "| Muestras:", ncol(counts), "\n")
print(table(metadata$condition))
cat("Genes con 0 conteos en todas las muestras:", sum(rowSums(counts) == 0), "\n")
lib <- data.frame(muestra = colnames(counts), conteos = colSums(counts),
                  condition = metadata$condition)
print(lib)
cat("Rango del tamaño de librería:", diff(range(lib$conteos)), "conteos (",
    round(100 * diff(range(lib$conteos)) / mean(lib$conteos), 2), "% de la media)\n")
write.csv(lib, file.path(out, "tamano_libreria.csv"), row.names = FALSE)

# Filtro del script de referencia visto en clase: > 10 conteos en al menos 3 muestras
keep <- rowSums(counts > 10) >= 3
cat("Genes antes del filtro:", nrow(counts), "| después:", sum(keep), "\n")

# 4. VÍA 1 · DESeq2 (median-of-ratios, binomial negativa, test de Wald)
# DESeq2 parte de la MATRIZ DE CONTEOS por gen,
# la misma que recibe edgeR, para que las dos vías se comparen en igualdad.
# (La variante con la corrección de longitud de tximport va al análisis de sensibilidad.)
dds <- DESeqDataSetFromMatrix(countData = counts, colData = metadata, design = ~ condition)
dds <- dds[keep, ]
# Lote = 1 en todas: no se incluye en el diseño (no varía).
# Edad y sexo están confundidos con la condición: diseño ~ condition.

# vst() pide > 1000 genes; con 37 se usa varianceStabilizingTransformation().
# Con réplicas casi idénticas el ajuste por defecto puede dar NaN: fitType = "mean".
vsd <- varianceStabilizingTransformation(dds, blind = TRUE, fitType = "mean")
pca <- plotPCA(vsd, intgroup = "condition", ntop = nrow(vsd), returnData = TRUE)
cat("% varianza PC1/PC2:", round(100 * attr(pca, "percentVar"), 1), "\n")
write.csv(pca, file.path(out, "pca_vst.csv"), row.names = FALSE)
write.csv(assay(vsd), file.path(out, "vst.csv"))

# DESeq() ajusta una curva media-dispersión. Si todas las dispersiones son mínimas
# (datos simulados) DESeq2 se niega; seguimos la alternativa que indica su mensaje.
dds_base <- dds
ajuste_dispersion <- "parametric (por defecto)"
dds <- tryCatch(DESeq(dds), error = function(e) {
  message("DESeq(): ", conditionMessage(e))
  message("-> se sigue la alternativa que indica DESeq2: dispersiones gen a gen como finales")
  ajuste_dispersion <<- "gen a gen"
  d <- estimateSizeFactors(dds); d <- estimateDispersionsGeneEst(d)
  dispersions(d) <- mcols(d)$dispGeneEst; nbinomWaldTest(d)
})
cat("Ajuste de dispersión usado:", ajuste_dispersion, "\n")
cat("Size factors DESeq2:", round(sizeFactors(dds), 3), "\n")
cat("Dispersión DESeq2 (rango):", signif(range(dispersions(dds)), 3), "\n")
res <- results(dds, contrast = c("condition", "Obeso1", "Normopeso"), alpha = 0.05)
summary(res)
res_deseq <- as.data.frame(res); res_deseq$gene <- rownames(res_deseq)
res_deseq <- res_deseq[order(res_deseq$padj, -abs(res_deseq$log2FoldChange)), ]
write.csv(res_deseq, file.path(out, "DESeq2_Obeso1_vs_Normopeso.csv"), row.names = FALSE)
norm <- counts(dds, normalized = TRUE)
write.csv(round(norm, 1), file.path(out, "conteos_normalizados_DESeq2.csv"))

# 5. VÍA 2 · edgeR (TMM, binomial negativa, quasi-likelihood F-test)
y <- DGEList(counts = counts[keep, ], group = metadata$condition)
y <- normLibSizes(y)                      # TMM (en versiones antiguas: calcNormFactors)
cat("Factores TMM:", round(y$samples$norm.factors, 3), "\n")
design <- model.matrix(~ condition, data = metadata)
y <- estimateDisp(y, design)
cat("Dispersión común edgeR:", signif(y$common.dispersion, 3), "\n")
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = "conditionObeso1")
res_edger <- as.data.frame(topTags(qlf, n = Inf, adjust.method = "BH"))
res_edger$gene <- rownames(res_edger)
write.csv(res_edger, file.path(out, "edgeR_Obeso1_vs_Normopeso.csv"), row.names = FALSE)
et <- exactTest(y, pair = c("Normopeso", "Obeso1"))   # variante clásica, de control
res_exact <- as.data.frame(topTags(et, n = Inf)); res_exact$gene <- rownames(res_exact)
write.csv(res_exact, file.path(out, "edgeR_exactTest.csv"), row.names = FALSE)

# 6. Comparativa de las dos vías
comp <- merge(res_deseq[, c("gene", "baseMean", "log2FoldChange", "lfcSE", "padj")],
              res_edger[, c("gene", "logCPM", "logFC", "FDR")], by = "gene")
names(comp) <- c("gene", "baseMean", "log2FC_DESeq2", "lfcSE_DESeq2", "padj_DESeq2",
                 "logCPM_edgeR", "log2FC_edgeR", "FDR_edgeR")
comp$FDR_edgeR_exact <- res_exact[comp$gene, "FDR"]
comp$DEG_DESeq2 <- comp$padj_DESeq2 < 0.05
comp$DEG_edgeR  <- comp$FDR_edgeR < 0.05
comp$DEG_LFC1   <- comp$DEG_DESeq2 & comp$DEG_edgeR & abs(comp$log2FC_DESeq2) > 1
comp$sentido <- ifelse(comp$log2FC_DESeq2 > 0, "Sube en Obeso 1", "Baja en Obeso 1")
comp <- comp[order(comp$padj_DESeq2, comp$gene), ]
write.csv(comp, file.path(out, "comparativa_DESeq2_edgeR.csv"), row.names = FALSE)

resumen <- data.frame(
  criterio = c("padj < 0.05", "padj < 0.05 y |log2FC| > 1"),
  DESeq2 = c(sum(comp$DEG_DESeq2), sum(comp$DEG_DESeq2 & abs(comp$log2FC_DESeq2) > 1)),
  edgeR  = c(sum(comp$DEG_edgeR),  sum(comp$DEG_edgeR & abs(comp$log2FC_edgeR) > 1)),
  ambas  = c(sum(comp$DEG_DESeq2 & comp$DEG_edgeR), sum(comp$DEG_LFC1)))
print(resumen)
write.csv(resumen, file.path(out, "resumen_dos_vias.csv"), row.names = FALSE)
cat("Correlación log2FC DESeq2-edgeR:", round(cor(comp$log2FC_DESeq2, comp$log2FC_edgeR), 4), "\n")

# 7. Análisis de sensibilidad: ¿qué genes resisten a otras decisiones de método?
sig <- function(p) !is.na(p) & p < 0.05
# a) DESeq2 con la corrección de longitud de transcrito de tximport. Con esta
#    entrada sí se puede ajustar una curva de dispersión (fitType = "mean"), que
#    lleva todas las dispersiones hacia un valor común: es la variante conservadora.
d_tx <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~ condition)[keep, ]
d_tx <- DESeq(d_tx, fitType = "mean", quiet = TRUE)
r_tx <- results(d_tx, contrast = c("condition", "Obeso1", "Normopeso"))
# b) DESeq2 sobre la cuantificación de kallisto
d_k <- DESeqDataSetFromMatrix(counts_k[keep, ], metadata, ~ condition)
d_k <- tryCatch(DESeq(d_k, quiet = TRUE), error = function(e) {
  d <- estimateSizeFactors(d_k); d <- estimateDispersionsGeneEst(d)
  dispersions(d) <- mcols(d)$dispGeneEst; nbinomWaldTest(d) })
r_k <- results(d_k, contrast = c("condition", "Obeso1", "Normopeso"))
g <- comp$gene
sens <- data.frame(gene = g,
  DESeq2_principal = sig(comp$padj_DESeq2), edgeR_QL = sig(comp$FDR_edgeR),
  edgeR_exacto = sig(comp$FDR_edgeR_exact), DESeq2_kallisto = sig(r_k[g, "padj"]),
  DESeq2_tximport_longitud = sig(r_tx[g, "padj"]))
sens$n_variantes <- rowSums(sens[, -1])
sens <- sens[sens$n_variantes > 0, ]
sens <- sens[order(-sens$n_variantes, sens$gene), ]
print(sens)
write.csv(sens, file.path(out, "sensibilidad_variantes.csv"), row.names = FALSE)

# Tabla de expresión por persona y gen (la pide la actividad): conteos normalizados
deg <- comp$gene[comp$DEG_DESeq2 & comp$DEG_edgeR]
tabla <- data.frame(gen = deg, round(norm[deg, muestras], 1),
                    log2FC = round(comp$log2FC_DESeq2[match(deg, comp$gene)], 2),
                    padj_DESeq2 = signif(comp$padj_DESeq2[match(deg, comp$gene)], 2),
                    FDR_edgeR = signif(comp$FDR_edgeR[match(deg, comp$gene)], 2))
write.csv(tabla, file.path(out, "tabla_expresion_persona_gen.csv"), row.names = FALSE)
print(tabla)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))