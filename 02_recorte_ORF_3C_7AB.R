# ---------------------------------------------------------------------
# 02_recorte_ORF_3C_7AB.R
# Recorta 3C, 7A y 7B exactamente al ORF de UU7 (estudio + referencias) y genera un log de cobertura por secuencia.
#
# Entrada: Sec_PIF.xlsx (no incluido en el repositorio: contiene datos de
#          pacientes). Ver README para la estructura esperada.
# Ejecutar con la raiz del repositorio como directorio de trabajo.
#
# Nota de transparencia: este script fue desarrollado con la asistencia de
# Claude (Anthropic) y revisado y verificado por la autora.
# ---------------------------------------------------------------------

# =====================================================================
# fasta ORF: FASTA de 3C, 7A y 7B recortados exactamente al ORF de UU7
# (secuencias del estudio + referencias), listos para alinear en Geneious.
#
# Salida (carpeta ORF/):
#   ORF_3C.fasta, ORF_7A.fasta, ORF_7B.fasta   (estudio + referencias, incluida UU7)
#   log_recorte_ORF.csv                        (cuanto del ORF cubre cada secuencia)
# Nombres: estudio = Codigo interno_<FIP|Enteric>; referencias = ACCESSION_GROUP
# =====================================================================

# ---- 0. PARAMETROS --------------------------------------------------
ruta_excel   <- "data/Sec_PIF.xlsx"   # ruta del Excel de entrada (EDITAR)
dir_salida   <- "ORF"            # carpeta de salida
hoja_orfs    <- "ORF_UU7"        # hoja opcional (NAME, FASTA) por si un ORF no esta en las hojas de referencia
min_nt       <- 100              # largo minimo para considerar una secuencia
min_valid    <- 0.90             # fraccion minima de caracteres IUPAC validos
min_cobert_orf <- 0              # fraccion minima del ORF que debe cubrir la secuencia (0 = incluir todas, parciales con aviso en el log)
ancho        <- 70               # caracteres por linea en el FASTA

# ---- 1. PAQUETES ----------------------------------------------------
verificar_paquetes <- function() {
  if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  if (!requireNamespace("Biostrings", quietly = TRUE)) BiocManager::install("Biostrings", update = FALSE, ask = FALSE)
  # Biostrings >= 2.77.1 movio el alineamiento al paquete pwalign
  if (packageVersion("Biostrings") >= "2.77.1" && !requireNamespace("pwalign", quietly = TRUE))
    BiocManager::install("pwalign", update = FALSE, ask = FALSE)
  suppressPackageStartupMessages({
    library(readxl); library(Biostrings)
    if (requireNamespace("pwalign", quietly = TRUE)) library(pwalign)   # despues de Biostrings
  })
}
verificar_paquetes()
dir.create(dir_salida, showWarnings = FALSE)

# ---- 2. REGIONES Y ORF -----------------------------------------------
# col = columna de secuencias del estudio; hoja = hoja de referencias;
# ref = fila UU7 usada para alinear (fragmento con flancos); orfs = filas con cada ORF de UU7
regiones <- list(
  `3C`  = list(col = "3C",  hoja = "Secuencias ref 3C",  ref = "UU7", orfs = c(`3C` = "UU7-ORF-3C")),
  `7AB` = list(col = "7AB", hoja = "Secuencias ref 7AB", ref = "UU7", orfs = c(`7A` = "UU7-ORF-7A", `7B` = "UU7-ORF-7B"))
)

# ---- 3. FUNCIONES ---------------------------------------------------
iupac_ok <- c("A","C","G","T","R","Y","S","W","K","M","B","D","H","V","N")

parse_fasta_celda <- function(x) {       # quita el encabezado ">" y los saltos de linea
  l <- unlist(strsplit(as.character(x), "\r?\n"))
  toupper(gsub("[^A-Za-z]", "", paste(l[!grepl("^>", l)], collapse = "")))
}
limpiar_seq <- function(x) {             # secuencia limpia o NA si no es secuencia valida
  if (is.na(x)) return(NA_character_)
  s <- toupper(gsub("\\s+", "", as.character(x)))
  if (nchar(s) < min_nt) return(NA_character_)
  ch <- strsplit(s, "")[[1]]
  if (mean(ch %in% c(iupac_ok, "-")) < min_valid) return(NA_character_)
  ch <- ch[ch != "-"]
  ch[!(ch %in% iupac_ok)] <- "N"
  paste(ch, collapse = "")
}
leer_hoja <- function(h) {
  d <- read_excel(ruta_excel, sheet = h)
  names(d) <- trimws(names(d)); d$NAME <- trimws(d$NAME); d
}
leer_ref <- function(hoja, nombre) {     # busca primero en la hoja de la region y luego en hoja_orfs
  buscar <- function(h) {
    if (!h %in% excel_sheets(ruta_excel)) return(NULL)
    d <- leer_hoja(h); f <- d$FASTA[d$NAME == nombre]
    if (length(f)) f[1] else NULL
  }
  f <- buscar(hoja)
  if (is.null(f)) f <- buscar(hoja_orfs)
  if (is.null(f)) stop("No se encontro '", nombre, "' en la hoja '", hoja, "' ni en '", hoja_orfs, "'")
  parse_fasta_celda(f)
}
sanitizar <- function(x) gsub("[^A-Za-z0-9._-]", "_", trimws(x))
grupo_en <- function(g) {                # PIF -> FIP; Sano infectado -> Enteric
  g <- trimws(g)
  out <- ifelse(g == "PIF", "FIP", ifelse(g == "Sano infectado", "Enteric", NA))
  if (anyNA(out)) warning("Grupos no reconocidos (se dejan tal cual): ", paste(unique(g[is.na(out)]), collapse = ", "))
  out[is.na(out)] <- sanitizar(g[is.na(out)])
  out
}
escribir_fasta <- function(nombres, secuencias, archivo, ancho = 70) {
  con <- file(archivo, open = "w", encoding = "UTF-8"); on.exit(close(con))
  for (i in seq_along(nombres)) {
    s <- secuencias[i]; ini <- seq(1, nchar(s), by = ancho)
    writeLines(c(paste0(">", nombres[i]), substring(s, ini, ini + ancho - 1)), con)
  }
}

# Ubica cada ORF dentro de la referencia UU7 por coincidencia exacta y lo valida
ubicar_orfs <- function(ref_seq, orfs_seq) {
  do.call(rbind, lapply(names(orfs_seq), function(nm) {
    s <- orfs_seq[[nm]]
    m <- matchPattern(DNAString(s), DNAString(ref_seq))
    if (length(m) < 1) stop("El ORF ", nm, " no se encuentra exacto dentro de la referencia UU7")
    ok <- nchar(s) %% 3 == 0 && startsWith(s, "ATG") && substring(s, nchar(s) - 2) %in% c("TAA", "TAG", "TGA")
    if (!ok) warning("ORF ", nm, ": longitud%%3, ATG o codon de parada no cumplen; revisar")
    data.frame(orf = nm, a = start(m)[1], b = end(m)[1], len = nchar(s))
  }))
}

# Alinea el fragmento completo dentro de la referencia (global-local) y recorta al ORF
matriz_nt <- nucleotideSubstitutionMatrix(match = 2, mismatch = -3, baseOnly = FALSE)
recortar_orf <- function(frag, ref_seq, a, b) {
  aln <- pairwiseAlignment(DNAString(frag), DNAString(ref_seq), type = "global-local",
                           substitutionMatrix = matriz_nt, gapOpening = -6, gapExtension = -1)
  P <- strsplit(as.character(alignedPattern(aln)), "")[[1]]
  S <- strsplit(as.character(alignedSubject(aln)), "")[[1]]
  refpos <- start(subject(aln)) - 1 + cumsum(S != "-")          # posicion en UU7 de cada columna
  dentro_base <- S != "-" & P != "-" & refpos >= a & refpos <= b  # bases alineadas dentro del ORF
  dentro_ins  <- S == "-" & P != "-" & refpos >= a & refpos < b   # inserciones internas del ORF
  seq_orf <- paste(P[dentro_base | dentro_ins], collapse = "")
  cubiertas <- sum(S != "-" & P != "-" & refpos >= a & refpos <= b)   # posiciones del ORF cubiertas
  list(seq = seq_orf, cobertura = cubiertas / (b - a + 1),
       ini = if (any(dentro_base)) min(refpos[dentro_base]) - a + 1 else NA,
       fin = if (any(dentro_base)) max(refpos[dentro_base]) - a + 1 else NA)
}

# ---- 4. SECUENCIAS DEL ESTUDIO ----------------------------------------
estudio <- read_excel(ruta_excel, sheet = "Hoja1", .name_repair = "minimal")
names(estudio) <- trimws(names(estudio))
estudio <- estudio[, names(estudio) != "Muestra", drop = FALSE]   # privacidad: se descarta si existe
estudio <- estudio[!is.na(estudio[["Codigo interno"]]), ]
estudio$nombre <- paste0(sanitizar(estudio[["Codigo interno"]]), "_", grupo_en(estudio[["Grupo"]]))

# ---- 5. RECORTE Y EXPORTACION -----------------------------------------
log_all <- list()
for (rg in names(regiones)) {
  cfg <- regiones[[rg]]
  ref_aln <- leer_ref(cfg$hoja, cfg$ref)
  orfs <- ubicar_orfs(ref_aln, setNames(lapply(cfg$orfs, function(n) leer_ref(cfg$hoja, n)), names(cfg$orfs)))
  message("Region ", rg, ": ", paste(sprintf("%s = nt %d-%d de UU7 (%d nt)", orfs$orf, orfs$a, orfs$b, orfs$len), collapse = "; "))

  # 5a. Estudio
  sec_e <- vapply(estudio[[cfg$col]], limpiar_seq, character(1), USE.NAMES = FALSE)
  est <- data.frame(nombre = estudio$nombre, tipo = "estudio", seq = sec_e, stringsAsFactors = FALSE)
  est <- est[!is.na(est$seq), ]

  # 5b. Referencias (sin las filas de ORF; la fila UU7 se incluye como referencia)
  dref <- leer_hoja(cfg$hoja)
  dref <- dref[!grepl("ORF", dref$NAME), ]
  acc  <- trimws(as.character(dref$ACCESSION))
  acc[is.na(acc) | acc == ""] <- dref$NAME[is.na(acc) | acc == ""]
  grp  <- trimws(as.character(dref$GROUP))
  grp[is.na(grp) | grp == "" | grp == "No se especifica"] <- "Unspecified"
  nom_r <- make.unique(sanitizar(paste0(acc, "_", grp)), sep = "_dup")        # ACCESSION_GROUP
  sec_r <- vapply(dref$FASTA, function(z) limpiar_seq(parse_fasta_celda(z)), character(1), USE.NAMES = FALSE)
  ref <- data.frame(nombre = nom_r, tipo = "referencia", seq = sec_r, stringsAsFactors = FALSE)
  ref <- ref[!is.na(ref$seq), ]

  todas <- rbind(est, ref)
  for (k in seq_len(nrow(orfs))) {
    o <- orfs[k, ]
    res <- lapply(todas$seq, recortar_orf, ref_seq = ref_aln, a = o$a, b = o$b)
    lg <- data.frame(region = rg, orf = o$orf, nombre = todas$nombre, tipo = todas$tipo,
                     largo_extraido = vapply(res, function(r) nchar(r$seq), numeric(1)),
                     largo_orf_UU7 = o$len,
                     cobertura_orf_pct = round(100 * vapply(res, function(r) r$cobertura, numeric(1)), 1),
                     orf_inicio = vapply(res, function(r) r$ini, numeric(1)),
                     orf_fin = vapply(res, function(r) r$fin, numeric(1)))
    lg$completo <- !is.na(lg$orf_inicio) & lg$orf_inicio == 1 & lg$orf_fin == o$len   # cubre desde el primer hasta el ultimo nt del ORF
    lg$nt_orf_sin_cubrir <- round(o$len * (1 - lg$cobertura_orf_pct / 100))               # deleciones internas o extremos sin secuencia
    lg$multiplo_de_3 <- lg$largo_extraido %% 3 == 0
    lg$incluida <- lg$cobertura_orf_pct >= 100 * min_cobert_orf & lg$largo_extraido > 0
    log_all[[paste(rg, o$orf)]] <- lg

    sel <- which(lg$incluida)
    archivo <- file.path(dir_salida, paste0("ORF_", o$orf, ".fasta"))
    escribir_fasta(todas$nombre[sel], vapply(res[sel], function(r) r$seq, character(1)), archivo, ancho)
    message("  ", o$orf, ": ", sum(lg$tipo[sel] == "estudio"), " secuencias del estudio + ",
            sum(lg$tipo[sel] == "referencia"), " referencias -> ", archivo,
            " (", sum(lg$incluida & !lg$completo), " con extremos incompletos)")
  }
}
log_df <- do.call(rbind, log_all)
write.csv(log_df, file.path(dir_salida, "log_recorte_ORF.csv"), row.names = FALSE, fileEncoding = "UTF-8")
message("Listo. Archivos en: ", normalizePath(dir_salida))
