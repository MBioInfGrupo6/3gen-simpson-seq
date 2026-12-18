# ==============================================================================
# 3gen-Simpson-Seq · Grupo 6 · Paso 1: control de calidad y reparación de pares
# Repara los pares R1/R2 y mide la calidad
#
#   BiocManager::install("ShortRead")
# ==============================================================================
suppressPackageStartupMessages(library(ShortRead))

raiz <- if (exists("raiz")) raiz else "."
dir_fq  <- file.path(raiz, "data", "fastq")       # FASTQ originales
dir_rep <- file.path(raiz, "data", "repaired")    # FASTQ reparados (salida)
dir_qc  <- file.path(raiz, "results", "qc_R")     # tablas y gráficos de calidad
dir.create(dir_rep, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_qc,  recursive = TRUE, showWarnings = FALSE)
muestras <- c("AbrahamSimpson", "HomerSimpson", "BartSimpson", "LisaSimpson", "MaggieSimpson")

# ------------------------------------------------------------------------------
# 1. Calidad de cada archivo 
# ------------------------------------------------------------------------------
resumen_fastq <- function(f) {
  fq <- readFastq(f)
  q  <- as(quality(fq), "matrix")                     # Phred por base (lecturas x posiciones)
  gc <- alphabetFrequency(sread(fq), baseOnly = TRUE)
  data.frame(archivo = basename(f),
             lecturas = length(fq),
             longitud_media = mean(width(fq)),
             phred_medio = round(mean(q, na.rm = TRUE), 1),
             pct_Q20 = round(100 * mean(q >= 20, na.rm = TRUE), 1),
             pct_Q30 = round(100 * mean(q >= 30, na.rm = TRUE), 1),
             pct_GC = round(100 * sum(gc[, c("G", "C")]) / sum(gc[, c("A", "C", "G", "T")]), 1))
}
archivos <- file.path(dir_fq, paste0(rep(muestras, each = 2), c("_R1", "_R2"), ".fastq.gz"))
calidad <- do.call(rbind, lapply(archivos, resumen_fastq))
print(calidad)
write.csv(calidad, file.path(dir_qc, "calidad_por_archivo.csv"), row.names = FALSE)

# Gráfico: calidad media por posición de la lectura (como el "per base quality" de FastQC)
png(file.path(dir_qc, "calidad_por_posicion.png"), width = 1600, height = 900, res = 150)
plot(NULL, xlim = c(1, 151), ylim = c(0, 42), xlab = "Posición en la lectura (pb)",
     ylab = "Phred medio", main = "Calidad media por posición (10 FASTQ)")
abline(h = c(20, 30), lty = 2, col = "grey60")
for (f in archivos) {
  q <- as(quality(readFastq(f)), "matrix")
  lines(colMeans(q, na.rm = TRUE), col = if (grepl("_R1", f)) "#1f5fa8" else "#d9822b")
}
legend("bottomleft", c("R1", "R2"), col = c("#1f5fa8", "#d9822b"), lwd = 2, bty = "n")
dev.off()

# ------------------------------------------------------------------------------
# 2. Comprobar el emparejamiento R1/R2 y repararlo
#    Cada archivo trae 64 lecturas copiadas del mate contrario (sufijo cambiado).
#    Solo se aceptan lecturas /1 en R1 y /2 en R2, en el mismo orden.
# ------------------------------------------------------------------------------
reparacion <- data.frame()
for (s in muestras) {
  r1 <- readFastq(file.path(dir_fq, paste0(s, "_R1.fastq.gz")))
  r2 <- readFastq(file.path(dir_fq, paste0(s, "_R2.fastq.gz")))
  id1 <- as.character(id(r1)); id2 <- as.character(id(r2))

  # ¿Dónde se descuadran los pares en los archivos originales?
  base1 <- sub("/[12]$", "", id1); base2 <- sub("/[12]$", "", id2)
  descuadre <- which(base1 != base2 | !grepl("/1$", id1) | !grepl("/2$", id2))[1]

  # Reparación: quedarse con /1 en R1 y /2 en R2 y emparejar por nombre
  r1 <- r1[grepl("/1$", id1)]; r2 <- r2[grepl("/2$", id2)]
  b1 <- sub("/1$", "", as.character(id(r1))); b2 <- sub("/2$", "", as.character(id(r2)))
  comunes <- b1[b1 %in% b2]
  r1 <- r1[match(comunes, b1)]; r2 <- r2[match(comunes, b2)]
  stopifnot(identical(sub("/1$", "", as.character(id(r1))), sub("/2$", "", as.character(id(r2)))))

  for (f in file.path(dir_rep, paste0(s, c("_R1", "_R2"), ".fastq.gz"))) if (file.exists(f)) file.remove(f)
  writeFastq(r1, file.path(dir_rep, paste0(s, "_R1.fastq.gz")), compress = TRUE)
  writeFastq(r2, file.path(dir_rep, paste0(s, "_R2.fastq.gz")), compress = TRUE)

  reparacion <- rbind(reparacion, data.frame(
    muestra = s, lecturas_originales = length(id1),
    lecturas_con_sufijo_cambiado_R1 = sum(grepl("/2$", id1)),
    lecturas_con_sufijo_cambiado_R2 = sum(grepl("/1$", id2)),
    primer_par_descuadrado = descuadre, pares_validos = length(comunes)))
}
print(reparacion)
write.csv(reparacion, file.path(dir_qc, "reparacion_pares.csv"), row.names = FALSE)
cat("FASTQ reparados en", dir_rep, "\n")

