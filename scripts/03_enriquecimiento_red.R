# ==============================================================================
# 3gen-Simpson-Seq · Grupo 6 · Paso 8 (opcional): enriquecimiento funcional y rutas
# Reactome: test hipergeométrico de los 9 genes diferencialmente expresados
#           frente a dos universos (todo el genoma y el panel de 37 genes).
# STRING:   red de interacción de esos 9 genes.
#
#
# ==============================================================================
out <- "results"
comp  <- read.csv(file.path(out, "comparativa_DESeq2_edgeR.csv"))
panel <- sort(comp$gene)
deg   <- sort(comp$gene[comp$DEG_DESeq2 & comp$DEG_edgeR])
cat("Genes diferencialmente expresados:", paste(deg, collapse = ", "), "\n")

# --- Reactome: conjuntos de genes por ruta (archivo GMT oficial) ---------------
zip_gmt <- tempfile(fileext = ".zip")
download.file("https://reactome.org/download/current/ReactomePathways.gmt.zip",
              zip_gmt, mode = "wb", quiet = TRUE)
lineas <- readLines(unz(zip_gmt, unzip(zip_gmt, list = TRUE)$Name[1]), warn = FALSE)
campos <- strsplit(lineas, "\t")
rutas  <- data.frame(stId = sapply(campos, `[`, 2), ruta = sapply(campos, `[`, 1))
genes_ruta <- lapply(campos, function(f) unique(f[-(1:2)]))
genoma <- unique(unlist(genes_ruta))
cat("Reactome:", length(genes_ruta), "rutas y", length(genoma), "genes\n")

# Análisis de sobrerrepresentación con la distribución hipergeométrica
ora <- function(universo, lista) {
  universo <- intersect(universo, genoma)
  lista <- intersect(lista, universo)
  K <- sapply(genes_ruta, function(g) length(intersect(g, universo)))
  k <- sapply(genes_ruta, function(g) length(intersect(g, lista)))
  usar <- K > 0 & k > 0
  res <- data.frame(rutas[usar, ], genes_lista = k[usar], genes_ruta = K[usar],
    p = phyper(k[usar] - 1, K[usar], length(universo) - K[usar], length(lista), lower.tail = FALSE),
    genes = sapply(genes_ruta[usar], function(g) paste(sort(intersect(g, lista)), collapse = ", ")))
  res$FDR <- p.adjust(res$p, method = "BH")
  res[order(res$p), ]
}

# Universo genoma (como una herramienta web) y universo panel (más estricto:
# el panel ya se eligió por su relación con la obesidad)
r_gen <- ora(genoma, deg)
r_pan <- ora(panel, deg)
write.csv(r_gen, file.path(out, "reactome_enriquecimiento_universo_genoma.csv"), row.names = FALSE)
write.csv(r_pan, file.path(out, "reactome_enriquecimiento_universo_panel.csv"), row.names = FALSE)
cat("\nUniverso genoma, 5 primeras rutas:\n"); print(head(r_gen[, c("ruta", "genes_lista", "FDR", "genes")], 5))
cat("\nUniverso panel, FDR mínimo:", signif(min(r_pan$FDR), 2), "\n")

# --- STRING: red de los genes diferencialmente expresados ---------------------
url <- paste0("https://string-db.org/api/tsv/network?identifiers=",
              paste(deg, collapse = "%0d"), "&species=9606&required_score=400")
red <- tryCatch(read.delim(url), error = function(e) NULL)
if (is.null(red)) {
  cat("\nNo se pudo conectar con STRING; se conserva", file.path(out, "string_red_DEG.csv"), "\n")
} else {
  write.csv(red, file.path(out, "string_red_DEG.csv"), row.names = FALSE)
  grado <- sort(table(c(red$preferredName_A, red$preferredName_B)), decreasing = TRUE)
  cat("\nSTRING:", nrow(red), "conexiones; gen con más conexiones:", names(grado)[1], "(", grado[1], ")\n")
}

