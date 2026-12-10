# ---------------------------------------------------------------------
# 01_exportar_fasta_por_region.R
# Exporta a FASTA las secuencias de Sec_PIF.xlsx (estudio + referencias GenBank), un archivo por region (S1 = dominio de fusion parcial, S2 = sitio de clivaje, 3C, 7AB).
#
# Entrada: Sec_PIF.xlsx (no incluido en el repositorio: contiene datos de
#          pacientes). Ver README para la estructura esperada.
# Ejecutar con la raiz del repositorio como directorio de trabajo.
#
# Nota de transparencia: este script fue desarrollado con la asistencia de
# Claude (Anthropic) y revisado y verificado por la autora.
# ---------------------------------------------------------------------

# =====================================================================
# Exportar a FASTA las secuencias de Sec_PIF.xlsx (estudio + referencias)
# Un archivo .fasta por región (S1, S2, 3C, 7AB) con ambos tipos de secuencia
#   - Estudio:     <Codigo interno>_<FIP|Enteric>        ej. 38-LA_FIP
#   - Referencias: <ACCESSION>_<GROUP>                     ej. FJ938053.1_Enteric
# =====================================================================

# ---- 0. PARAMETROS --------------------------------------------------
ruta_excel <- "data/Sec_PIF.xlsx"   # ruta del Excel de entrada (EDITAR)
dir_salida <- "fasta"          # carpeta de salida
min_nt     <- 100              # largo minimo para considerar una secuencia
min_valid  <- 0.90             # fraccion minima de caracteres IUPAC validos
ancho      <- 70               # caracteres por linea en el FASTA

# ---- 1. PAQUETES ----------------------------------------------------
if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
library(readxl)
dir.create(dir_salida, showWarnings = FALSE)

# ---- 2. REGIONES: columna de secuencias y hoja de referencias --------
regiones <- list(
  S1    = list(col = "S1 (1058-1060)",           hoja = "Secuencias ref S1"),
  S2    = list(col = "S2 (Sitio clivaje S1/S2)", hoja = "Secuencias ref S2"),
  `3C`  = list(col = "3C",                       hoja = "Secuencias ref 3C"),
  `7AB` = list(col = "7AB",                      hoja = "Secuencias ref 7AB")
)

# ---- 3. FUNCIONES ---------------------------------------------------
iupac <- c("A","C","G","T","R","Y","S","W","K","M","B","D","H","V","N")

# Devuelve la secuencia limpia (mayusculas, sin espacios ni saltos de linea)
# o NA si el contenido no es una secuencia valida ("PENDIENTE", "BAJA CALIDAD", vacio, etc.)
limpiar_seq <- function(x) {
  if (is.na(x)) return(NA_character_)
  s <- toupper(gsub("\\s+", "", as.character(x)))
  if (nchar(s) < min_nt) return(NA_character_)
  ch <- strsplit(s, "")[[1]]
  if (mean(ch %in% iupac) < min_valid) return(NA_character_)
  s
}

# Quita el encabezado ">" y los saltos de linea de un FASTA completo guardado en una celda
parse_fasta_celda <- function(x) {
  if (is.na(x)) return(NA_character_)
  l <- unlist(strsplit(as.character(x), "\r?\n"))
  limpiar_seq(paste(l[!grepl("^>", l)], collapse = ""))
}

# Nombres seguros para FASTA (sin espacios ni caracteres raros)
sanitizar <- function(x) gsub("[^A-Za-z0-9._-]", "_", trimws(x))

# Escribe un FASTA con lineas de ancho fijo
escribir_fasta <- function(nombres, secuencias, archivo, ancho = 70) {
  con <- file(archivo, open = "w", encoding = "UTF-8")
  on.exit(close(con))
  for (i in seq_along(nombres)) {
    s <- secuencias[i]
    inicios <- seq(1, nchar(s), by = ancho)
    writeLines(c(paste0(">", nombres[i]), substring(s, inicios, inicios + ancho - 1)), con)
  }
}

# Grupo en ingles para las secuencias del estudio
grupo_en <- function(g) {
  g <- trimws(g)
  out <- ifelse(g == "PIF", "FIP", ifelse(g == "Sano infectado", "Enteric", NA))
  if (anyNA(out)) warning("Grupos no reconocidos (se dejan tal cual): ",
                          paste(unique(g[is.na(out)]), collapse = ", "))
  out[is.na(out)] <- sanitizar(g[is.na(out)])
  out
}

# ---- 4. LECTURA DE LAS SECUENCIAS DEL ESTUDIO ------------------------
estudio <- read_excel(ruta_excel, sheet = "Hoja1", .name_repair = "minimal")
names(estudio) <- trimws(names(estudio))
estudio <- estudio[, names(estudio) != "Muestra", drop = FALSE]   # privacidad: se descarta si existe
estudio <- estudio[!is.na(estudio[["Codigo interno"]]), ]

estudio$id    <- sanitizar(estudio[["Codigo interno"]])
estudio$grupo <- grupo_en(estudio[["Grupo"]])

# ---- 5. UN FASTA POR REGION -------------------------------------------
for (rg in names(regiones)) {
  cfg <- regiones[[rg]]
  if (!cfg$col %in% names(estudio)) {
    warning("No se encontro la columna '", cfg$col, "'; se omite la region ", rg)
    next
  }

  # 5a. Secuencias del estudio: codigo_grupo
  sec_e <- vapply(estudio[[cfg$col]], limpiar_seq, character(1))
  ok_e  <- !is.na(sec_e)
  nom_e <- paste0(estudio$id, "_", estudio$grupo)[ok_e]
  sec_e <- sec_e[ok_e]

  # 5b. Referencias: ACCESSION_GROUP
  ref <- read_excel(ruta_excel, sheet = cfg$hoja)
  names(ref) <- trimws(names(ref))                      # "ACCESSION   " -> "ACCESSION"
  acc <- trimws(as.character(ref$ACCESSION))
  acc[is.na(acc) | acc == ""] <- trimws(as.character(ref$NAME))[is.na(acc) | acc == ""]
  grp <- trimws(as.character(ref$GROUP))
  grp[is.na(grp) | grp == "" | grp == "No se especifica"] <- "Unspecified"
  sec_r <- vapply(ref$FASTA, parse_fasta_celda, character(1))

  nom_r <- sanitizar(paste0(acc, "_", grp))
  # Si el mismo ACCESSION_GROUP se repite (p. ej. UU7 y sus ORF), se agrega el NAME para distinguirlos
  rep <- nom_r %in% nom_r[duplicated(nom_r)]
  nom_r[rep] <- paste0(nom_r[rep], "_", sanitizar(ref$NAME[rep]))
  nom_r <- make.unique(nom_r, sep = "_dup")

  ok_r  <- !is.na(sec_r)
  nom_r <- nom_r[ok_r]
  sec_r <- sec_r[ok_r]

  # 5c. Escritura
  archivo <- file.path(dir_salida, paste0("secuencias_", rg, ".fasta"))
  escribir_fasta(c(nom_e, nom_r), c(sec_e, sec_r), archivo, ancho)
  message(rg, ": ", length(nom_e), " secuencias del estudio + ",
          length(nom_r), " referencias -> ", archivo)
}

message("Listo. Archivos en: ", normalizePath(dir_salida))
