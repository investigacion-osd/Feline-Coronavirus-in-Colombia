# ---------------------------------------------------------------------
# 03_polimorfismos_PIF_vs_sano.R
# Llama polimorfismos de FCoV (Spike, 3c, 7ab) frente a UU7, compara PIF vs sano infectado (Fisher, OR, FDR-BH) y genera tablas y figuras.
#
# Entrada: Sec_PIF.xlsx (no incluido en el repositorio: contiene datos de
#          pacientes). Ver README para la estructura esperada.
# Ejecutar con la raiz del repositorio como directorio de trabajo.
#
# Nota de transparencia: este script fue desarrollado con la asistencia de
# Claude (Anthropic) y revisado y verificado por la autora.
# ---------------------------------------------------------------------

# =====================================================================
# Polimorfismos de FCoV (Spike, 3c, 7ab): PIF vs Sano infectado, ref. UU7
# Reproducible: se puede re-ejecutar al agregar secuencias pendientes.
# =====================================================================

# ---- 0. PARAMETROS (lo unico que se edita) --------------------------
ruta_excel   <- "data/Sec_PIF.xlsx"          # ruta del Excel de entrada (EDITAR)
dir_salida   <- "resultados"            # carpeta de salida
hoja_orfs    <- "ORF_UU7"   # hoja opcional (NAME, FASTA) con ORF de UU7 que no esten en las hojas de referencia, p. ej. UU7-ORF-SPIKE
ruta_asign   <- "asignacion_ambiguos.csv" # opcional: Codigo interno,region,refpos,base
min_nt       <- 100    # largo minimo para considerar una secuencia
min_valid    <- 0.90   # fraccion minima de caracteres IUPAC validos
min_cobert   <- 0      # cobertura minima para INCLUIR (0 = no se excluye ninguna secuencia por cobertura)
cobert_alerta <- 0.90  # cobertura < esto: se incluye pero se marca en QC para revision
max_ambig    <- 0.05   # fraccion maxima de bases ambiguas
ident_alerta <- 0.85   # identidad < esto: se incluye pero se lista en QC
desfase_marcadores <- -11 # numeracion UU7 = numeracion de la literatura + desfase. El Met del marcador M1058L esta en el aa 1047 de UU7
                          # (verificado: 12/14 referencias FIP tienen Leu ahi y 0/8 Enteric); S1060A = aa 1049 (Ser)
incluir_sinonimas <- TRUE  # FALSE = tabla principal solo con variantes que cambian la proteina
frec_fija    <- 0.90   # variante fijada si esta en >= 90% de pacientes en AMBOS grupos
min_portad   <- 2      # portadores totales minimos para tabla principal
gap_open  <- -20   # penalizacion por abrir un gap (antes -6)
gap_ext   <- -4    # penalizacion por extender un gap (antes -1)


# ---- 1. PAQUETES ----------------------------------------------------
verificar_paquetes <- function() {
  cran <- c("readxl", "openxlsx", "tidyverse", "pheatmap")
  falt <- cran[!sapply(cran, requireNamespace, quietly = TRUE)]
  if (length(falt)) install.packages(falt)
  if (!requireNamespace("Biostrings", quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install("Biostrings", update = FALSE, ask = FALSE)
  }
  # Biostrings >= 2.77.1 movio el alineamiento al paquete pwalign
  if (packageVersion("Biostrings") >= "2.77.1" && !requireNamespace("pwalign", quietly = TRUE))
    BiocManager::install("pwalign", update = FALSE, ask = FALSE)
  suppressPackageStartupMessages({
    library(readxl); library(openxlsx); library(tidyverse)
    library(Biostrings); library(pheatmap)
    if (requireNamespace("pwalign", quietly = TRUE)) library(pwalign)   # va despues de Biostrings
  })
}
verificar_paquetes()
`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a
dir.create(dir_salida, showWarnings = FALSE)

# ---- 2. DEFINICION DE REGIONES --------------------------------------
# Cada region: columna de secuencia, hoja de referencia, nombre de la
# referencia de alineamiento y ORF(s) a anotar dentro de ella.
regiones <- list(
  S1  = list(col = "S1 (1058-1060)",         hoja = "Secuencias ref S1",  ref = "UU7-ORF-SPIKE", orfs = c(S  = "UU7-ORF-SPIKE")),
  S2  = list(col = "S2 (Sitio clivaje S1/S2)", hoja = "Secuencias ref S1", ref = "UU7-ORF-SPIKE", orfs = c(S  = "UU7-ORF-SPIKE")),
  `3C`  = list(col = "3C",  hoja = "Secuencias ref 3C",  ref = "UU7", orfs = c(`3C` = "UU7-ORF-3C")),
  `7AB` = list(col = "7AB", hoja = "Secuencias ref 7AB", ref = "UU7", orfs = c(`7A` = "UU7-ORF-7A", `7B` = "UU7-ORF-7B"))
)
# Hojas de referencias externas por region (validacion con referencias FIP y Enteric)
hoja_ref_region <- c(S1 = "Secuencias ref S1", S2 = "Secuencias ref S2", `3C` = "Secuencias ref 3C", `7AB` = "Secuencias ref 7AB")

# ---- 3. FUNCIONES DE LECTURA ----------------------------------------
parse_fasta_celda <- function(x) {            # quita encabezado ">" y saltos de linea
  l <- unlist(strsplit(as.character(x), "\r?\n"))
  toupper(gsub("[^A-Za-z]", "", paste(l[!grepl("^>", l)], collapse = "")))
}
leer_ref <- function(hoja, nombre) {
  # Busca la referencia 'nombre' en la hoja indicada y, si no esta, en la hoja opcional 'hoja_orfs'
  buscar <- function(h) {
    if (!h %in% excel_sheets(ruta_excel)) return(NULL)
    d <- read_excel(ruta_excel, sheet = h)
    names(d) <- trimws(names(d)); d$NAME <- trimws(d$NAME)
    f <- d$FASTA[d$NAME == nombre]
    if (length(f)) f[1] else NULL
  }
  f <- buscar(hoja) %||% buscar(hoja_orfs)
  if (is.null(f)) stop("No se encontro la referencia '", nombre, "' en la hoja '", hoja, "' ni en la hoja '", hoja_orfs,
                       "'. Agrega una hoja '", hoja_orfs, "' con columnas NAME y FASTA que la contenga.")
  parse_fasta_celda(f)
}

iupac_ok <- c("A","C","G","T","R","Y","S","W","K","M","B","D","H","V","N")
iupac_amb <- c(R="AG", Y="CT", S="CG", W="AT", K="GT", M="AC", B="CGT", D="AGT", H="ACT", V="ACG")

limpiar_seq <- function(x) {
  # Devuelve secuencia limpia (mayus., sin espacios ni '-') o NA si no es secuencia valida.
  if (is.na(x)) return(NA_character_)
  s <- toupper(gsub("\\s+", "", as.character(x)))
  if (nchar(s) < min_nt) return(NA_character_)
  ch <- strsplit(s, "")[[1]]
  if (mean(ch %in% c(iupac_ok, "-")) < min_valid) return(NA_character_)
  ch <- ch[ch != "-"]
  ch[!(ch %in% iupac_ok)] <- "N"          # caracteres no validos (<=10%) -> no determinado
  if (length(ch) < min_nt) return(NA_character_)
  paste(ch, collapse = "")
}

# ---- 4. ALINEAMIENTO Y LLAMADO DE VARIANTES --------------------------
matriz_nt <- nucleotideSubstitutionMatrix(match = 2, mismatch = -3, baseOnly = FALSE)

alinear <- function(frag, ref) {
  pairwiseAlignment(DNAString(frag), DNAString(ref), type = "global-local",
                    substitutionMatrix = matriz_nt, gapOpening = gap_open, gapExtension = gap_ext)
}

# Convierte el alineamiento en tabla columna a columna con la posicion en la referencia
tabla_columnas <- function(aln) {
  P <- strsplit(as.character(alignedPattern(aln)), "")[[1]]
  S <- strsplit(as.character(alignedSubject(aln)), "")[[1]]
  ini <- start(subject(aln))
    rp <- ini - 1 + cumsum(S != "-")                       # posicion acumulada en la referencia (tambien en columnas con gap de la ref)
  tibble(P = P, S = S, refpos = ifelse(S == "-", NA, rp), prev = rp)
}

# Ubica los ORF dentro de la referencia y los valida
ubicar_orfs <- function(ref_seq, orfs_seq) {
  map2_dfr(names(orfs_seq), orfs_seq, function(nm, s) {
    if (identical(s, ref_seq)) { a <- 1L; b <- nchar(s) }
    else {
      m <- matchPattern(DNAString(s), DNAString(ref_seq))
      if (length(m) < 1) stop("ORF ", nm, " no se encuentra exacto en la referencia")
      a <- start(m)[1]; b <- end(m)[1]
    }
    ok <- (nchar(s) %% 3 == 0) && startsWith(s, "ATG") && substring(s, nchar(s) - 2) %in% c("TAA","TAG","TGA")
    if (!ok) warning("ORF ", nm, ": longitud%%3, ATG o stop NO cumplen; revisar")
    tibble(orf = nm, a = a, b = b, seq = s, ok = ok)
  })
}

traducir <- function(s) {      # traduccion propia: codones con ambiguos -> "X"; compatible con cualquier version de Biostrings
  s <- toupper(s); n <- nchar(s) %/% 3
  if (n == 0) return("")
  cod <- substring(s, 3 * (seq_len(n)) - 2, 3 * seq_len(n))
  aa <- unname(GENETIC_CODE[cod]); aa[is.na(aa)] <- "X"
  paste(aa, collapse = "")
}
aa3 <- c(A="Ala",R="Arg",N="Asn",D="Asp",C="Cys",Q="Gln",E="Glu",G="Gly",H="His",I="Ile",L="Leu",K="Lys",
         M="Met",F="Phe",P="Pro",S="Ser",T="Thr",W="Trp",Y="Tyr",V="Val",`*`="Ter",X="Xaa")
transic <- c("AG","GA","CT","TC")

# Llama variantes de una muestra en una region. Devuelve lista(variantes, sitios, ambiguos, trunc, qc)
llamar_muestra <- function(id, aln, frag, region, ref_seq, orfs, asign) {
  col <- tabla_columnas(aln)
  n_frag <- nchar(frag)
  ambi <- sum(strsplit(frag, "")[[1]] %in% c(names(iupac_amb), "N"))
  amb_frac <- ambi / n_frag
  alin <- col$P != "-" & col$S != "-"
  cobert <- sum(alin) / n_frag
  ident <- sum(col$P[alin] == col$S[alin]) / max(sum(alin), 1)
  qc <- tibble(`Codigo interno` = id, region = region, largo = n_frag,
               ref_inicio = start(subject(aln)), ref_fin = end(subject(aln)),
               identidad = round(100 * ident, 1), cobertura = round(100 * cobert, 1),
               pct_ambiguas = round(100 * amb_frac, 2),
               gaps = sum(col$P == "-" | col$S == "-"))
  # control: stops traduciendo el fragmento directamente en el marco del ORF (solo S1/S2)
  qc$stops_marco_directo <- NA_integer_
  if (any(orfs$orf == "S")) {
    o_s <- orfs[orfs$orf == "S", ][1, ]
    off <- (3 - ((start(subject(aln)) - o_s$a) %% 3)) %% 3
    qc$stops_marco_directo <- sum(strsplit(traducir(substring(frag, off + 1)), "")[[1]] == "*")
  }
  incluida <- cobert >= min_cobert && amb_frac <= max_ambig
  qc$incluida <- incluida
  qc$motivo <- case_when(!incluida & cobert < min_cobert ~ "cobertura < umbral",
                         !incluida ~ "ambiguas > 5%", TRUE ~ "incluida")
  qc$revision_identidad <- ident < ident_alerta
  qc$revision_cobertura <- cobert < cobert_alerta
  if (!incluida) return(list(qc = qc))

  # aplicar asignaciones manuales de ambiguos (si existen)
  if (!is.null(asign)) {
    a <- asign %>% filter(`Codigo interno` == id, region == !!region)
    for (k in seq_len(nrow(a))) {
      i <- which(col$refpos == a$refpos[k] & col$P != "-")
      if (length(i) == 1) col$P[i] <- toupper(a$base[k])
    }
  }
  ar <- col %>% mutate(i = row_number())

  # --- sitios determinados (sustitucion o ref) y deleciones ---
  sit <- ar %>% filter(S != "-", S %in% c("A","C","G","T"), P %in% c("A","C","G","T","-")) %>%
    transmute(refpos, base = P)
  # --- ambiguos reales (no N) ---
  amb <- ar %>% filter(S != "-", P %in% names(iupac_amb)) %>%
    transmute(`Codigo interno` = id, region = region, refpos,
              iupac = P, bases_posibles = iupac_amb[P], incluye_base_ref = map2_lgl(iupac_amb[P], S, ~ grepl(.y, .x)))

  # --- nivel aminoacidico: codones completamente determinados, en el contexto de la muestra ---
    # Los codones a +-3 nt de un indel se consideran NO determinados a nivel aa: un indel mal colocado por el alineamiento
  # desplaza los codones y genera falsas paradas y cambios de aa
  ind_pos <- ar %>% filter(P == "-" | S == "-") %>%
    filter(!(S == "-" & (is.na(prev) | prev >= end(subject(aln))))) %>%
    transmute(pos = ifelse(is.na(refpos), prev, refpos)) %>% pull(pos)
  cerca_indel <- unique(unlist(lapply(ind_pos, function(p) (p - 3):(p + 3))))
  bmap <- setNames(sit$base, as.character(sit$refpos))
  bmap <- bmap[!(names(bmap) %in% as.character(cerca_indel))]
  cod <- map_dfr(seq_len(nrow(orfs)), function(k) {
    o <- orfs[k, ]; n <- nchar(o$seq) %/% 3
    p1 <- o$a + 3 * (seq_len(n) - 1)
    g <- function(d) unname(bmap[as.character(p1 + d)])
    cs <- paste0(g(0), g(1), g(2))
    det <- grepl("^[ACGT]{3}$", cs)
    tibble(orf = o$orf, ppos = seq_len(n), cod_ref = substring(o$seq, 3 * seq_len(n) - 2, 3 * seq_len(n)), cod_alt = cs)[det, ]
  })
  if (nrow(cod)) cod <- cod %>% mutate(
    aa_ref = unname(GENETIC_CODE[cod_ref]), aa_alt = unname(GENETIC_CODE[cod_alt]),
    tipo = case_when(aa_ref == aa_alt ~ "sinónima", aa_alt == "*" ~ "stop",
                     ppos == 1 & aa_alt != "M" ~ "pérdida inicio/stop", aa_ref == "*" ~ "pérdida inicio/stop",
                     TRUE ~ "no sinónima"),
    `Codigo interno` = id, region = region)
  else cod <- tibble(orf = character(), ppos = integer(), cod_ref = character(), cod_alt = character(),
                     aa_ref = character(), aa_alt = character(), tipo = character(), `Codigo interno` = character(), region = character())

  # --- eventos: sustituciones ---
  sub <- ar %>% filter(S %in% c("A","C","G","T"), P %in% c("A","C","G","T"), P != S) %>%
    transmute(refpos, ref = S, alt = P, evento = "sub", len = 1L)
  # --- indels colapsados ---
  ref_fin_aln <- end(subject(aln))
  ind0 <- ar %>% filter(P == "-" | S == "-") %>%
        filter(!(S == "-" & (is.na(prev) | prev >= ref_fin_aln | prev < start(subject(aln)))))   # voladizos terminales (5' y 3'): no son inserciones
  ind <- if (nrow(ind0) == 0) tibble(refpos = integer(), ref = character(), alt = character(), evento = character(), len = integer()) else ind0 %>%
    mutate(tipo = ifelse(P == "-", "del", "ins"),
           grp = cumsum(tipo != dplyr::lag(tipo, default = dplyr::first(tipo)) | i != dplyr::lag(i, default = dplyr::first(i)) + 1)) %>%
    group_by(grp, tipo) %>%
    summarise(refpos = if (dplyr::first(tipo) == "del") min(refpos, na.rm = TRUE) else dplyr::first(prev),
              len = n(), ref = paste(S[S != "-"], collapse = ""), alt = paste(P[P != "-"], collapse = ""),
              .groups = "drop") %>%
    transmute(refpos, ref, alt, evento = tipo, len)
  ev <- bind_rows(sub, ind)

  # --- anotacion por ORF ---
  anot <- function(e) {
    pos <- e$refpos
    o <- orfs[orfs$a <= pos & orfs$b >= pos, ]
    if (e$evento == "ins") o <- orfs[orfs$a <= pos & orfs$b > pos, ]
    if (!nrow(o)) return(tibble(orf = NA, cpos = NA, ppos = NA, aa_ref = NA, aa_alt = NA, tipo = "no codificante", marcador = NA))
    o <- o[1, ]
    cpos <- e$refpos - o$a + 1
    if (e$evento == "sub") {
      cod_i <- (cpos - 1) %/% 3 + 1
      cod_ref <- substring(o$seq, 3 * cod_i - 2, 3 * cod_i)
      cod_alt <- strsplit(cod_ref, "")[[1]]
      cod_alt[(cpos - 1) %% 3 + 1] <- e$alt      # efecto INDIVIDUAL sobre el codon de referencia (el efecto en contexto va en Polimorfismos_aa)
      cod_alt <- paste(cod_alt, collapse = "")
      ar_ <- traducir(cod_ref); aa_ <- traducir(cod_alt)
      tipo <- case_when(ar_ == aa_ ~ "sinónima",
                        aa_ == "*" ~ "stop",
                        cod_i == 1 & aa_ != "M" ~ "pérdida inicio/stop",
                        ar_ == "*" ~ "pérdida inicio/stop",
                        TRUE ~ "no sinónima")
      tibble(orf = o$orf, cpos = cpos, ppos = cod_i, aa_ref = ar_, aa_alt = aa_, tipo = tipo, marcador = NA)
    } else {
      tibble(orf = o$orf, cpos = cpos, ppos = (cpos - 1) %/% 3 + 1, aa_ref = NA, aa_alt = NA,
             tipo = ifelse(e$len %% 3 == 0, "indel en marco", "frameshift"), marcador = NA)
    }
  }
  if (nrow(ev)) {
    an <- map_dfr(seq_len(nrow(ev)), ~ anot(ev[.x, ]))
    ev <- bind_cols(ev, an) %>% mutate(`Codigo interno` = id, region = region) %>% arrange(refpos)
    # indels cercanos (<=30 nt) cuyo efecto neto es multiplo de 3 se compensan: el marco se conserva (no son frameshift)
    idx <- which(ev$evento %in% c("del", "ins") & !is.na(ev$orf))
    if (length(idx) > 1) {
      gr   <- cumsum(c(TRUE, diff(ev$refpos[idx]) > 30))
      neto <- tapply(ifelse(ev$evento[idx] == "ins", ev$len[idx], -ev$len[idx]), gr, sum)
      nn   <- table(gr)
      comp <- as.integer(names(nn))[nn >= 2 & (neto[names(nn)] %% 3 == 0)]
      ev$tipo[idx[gr %in% comp]] <- "indel compensado (marco conservado)"
    }
  } else ev <- tibble()

    # --- truncaciones: traduccion DIRECTA de la secuencia desde su propio ATG (no depende de donde el alineamiento ponga los gaps) ---
  tr <- map_dfr(seq_len(nrow(orfs)), function(k) {
    o <- orfs[k, ]
    if (start(subject(aln)) > o$a || end(subject(aln)) < o$b) return(tibble())
    i <- which(!is.na(col$refpos) & col$refpos == o$a)[1]
    if (is.na(i)) return(tibble())
    pos_seq <- sum(col$P[seq_len(i)] != "-")                        # posicion en la secuencia del primer nt del ORF
    atg <- which(substring(frag, seq_len(nchar(frag) - 2), seq_len(nchar(frag) - 2) + 2) == "ATG")
    atg <- atg[abs(atg - pos_seq) <= 9]                              # ATG de inicio esperado (+-9 nt)
    ref_len <- nchar(o$seq) / 3 - 1
    if (!length(atg))                                                # sin ATG cerca del inicio: no se puede evaluar
      return(tibble(`Codigo interno` = id, region = region, orf = o$orf, long_prot = NA_real_, long_ref = ref_len,
                    aa_stop = NA_integer_, truncada = NA))
    st <- atg[which.min(abs(atg - pos_seq))]
    p <- strsplit(traducir(substring(frag, st)), "")[[1]]
    stop_i <- which(p == "*")[1]
    tibble(`Codigo interno` = id, region = region, orf = o$orf, long_prot = ifelse(is.na(stop_i), length(p), stop_i - 1),
           long_ref = ref_len, aa_stop = stop_i, truncada = !is.na(stop_i) && (stop_i - 1) < ref_len)
  })
  list(qc = qc, variantes = ev, sitios = sit %>% mutate(`Codigo interno` = id, region = region),
       ambiguos = amb, trunc = tr,
       cod_det = cod %>% select(`Codigo interno`, region, orf, ppos),
       codones = cod %>% filter(cod_ref != cod_alt))
}

# ---- 5. LECTURA DE DATOS --------------------------------------------
datos <- read_excel(ruta_excel, sheet = "Hoja1", .name_repair = "minimal") %>%
  select(-any_of("Muestra")) %>%                    # PRIVACIDAD: se elimina si existe
  filter(!is.na(`Codigo interno`)) %>%
  mutate(`Codigo interno` = trimws(`Codigo interno`),
         Grupo = trimws(Grupo),
         paciente = sub("^0+", "", sub("-.*$", "", `Codigo interno`)))
message("Muestras: ", nrow(datos), " | Pacientes: ", n_distinct(datos$paciente))
asign <- if (file.exists(ruta_asign)) read_csv(ruta_asign, show_col_types = FALSE) else NULL

# ---- 6. PROCESAMIENTO POR REGION ------------------------------------
# Ventana del motivo de clivaje S1/S2 (se ubica automaticamente en UU7: RSRRARR + P1)
spike_aa <- traducir(leer_ref("Secuencias ref S1", "UU7-ORF-SPIKE"))
m_cl <- regexpr("RSRRARR", spike_aa)
ventana_clivaje <- if (m_cl > 0) c(as.integer(m_cl), as.integer(m_cl) + 7L) else c(NA_integer_, NA_integer_)
message("Motivo de clivaje S1/S2 en UU7: aa ", ventana_clivaje[1], "-", ventana_clivaje[2])
res <- list(); orfs_all <- list()
for (rg in names(regiones)) {
  cfg <- regiones[[rg]]
  ref_aln <- leer_ref(cfg$hoja, cfg$ref)
  orfs <- ubicar_orfs(ref_aln, setNames(map_chr(cfg$orfs, ~ leer_ref(cfg$hoja, .x)), names(cfg$orfs)))
  orfs_all[[rg]] <- orfs
  seqs <- map_chr(datos[[cfg$col]], limpiar_seq)
  res[[rg]] <- map(seq_len(nrow(datos)), function(i) {
    id <- datos$`Codigo interno`[i]
    if (is.na(seqs[i])) return(list(qc = tibble(`Codigo interno` = id, region = rg, incluida = FALSE, motivo = "sin secuencia valida (NA/pendiente/baja calidad)")))
    llamar_muestra(id, alinear(seqs[i], ref_aln), seqs[i], rg, ref_aln, orfs, asign)
  })
  # mensaje de verificacion de inicio real (S1 ~ nt 3049; S2 ~ nt 2272)
  q <- bind_rows(map(res[[rg]], "qc")) %>% filter(incluida)
  if (nrow(q)) message(rg, ": inicio real en la referencia = ", paste(sort(unique(q$ref_inicio)), collapse = ", "))
}
junta <- function(campo) bind_rows(map(res, ~ bind_rows(map(.x, campo))))
qc   <- junta("qc") %>% left_join(datos %>% select(`Codigo interno`, Grupo, paciente), by = "Codigo interno")
vars <- junta("variantes"); sitios <- junta("sitios"); amb <- junta("ambiguos"); trunc <- junta("trunc")

# ---- 6b. VALIDACION EXTERNA: mismo pipeline sobre las referencias de las hojas (sin UU7) ----
ref_res <- list(); ref_info <- list()
for (rg in names(regiones)) {
  cfg <- regiones[[rg]]
  ref_aln <- leer_ref(cfg$hoja, cfg$ref)
  dref <- read_excel(ruta_excel, sheet = hoja_ref_region[[rg]])
  names(dref) <- trimws(names(dref))
  dref <- dref %>% mutate(NAME = trimws(NAME), ACCESSION = trimws(as.character(ACCESSION)), GROUP = trimws(as.character(GROUP))) %>%
    filter(!grepl("ORF", NAME), NAME != "UU7", !grepl("^FJ938053", ACCESSION),
           !(tolower(GROUP) %in% "outgroup"))
  acc  <- ifelse(is.na(dref$ACCESSION) | dref$ACCESSION == "", dref$NAME, dref$ACCESSION)
  g_en <- ifelse(dref$GROUP %in% c("FIP", "Enteric"), dref$GROUP, "No se especifica")
  ids  <- make.unique(paste0(acc, "_", ifelse(g_en == "No se especifica", "Unspecified", g_en)), sep = "_dup")  # ACCESSION_GROUP
  seqs <- map_chr(dref$FASTA, ~ limpiar_seq(parse_fasta_celda(.x)))
  ref_info[[rg]] <- tibble(`Codigo interno` = ids, region = rg, grupo_ref = g_en, NAME = dref$NAME,
                           COUNTRY = if ("COUNTRY" %in% names(dref)) dref$COUNTRY else NA)
  ref_res[[rg]] <- map(seq_along(ids), function(i) {
    if (is.na(seqs[i])) return(list(qc = tibble(`Codigo interno` = ids[i], region = rg, incluida = FALSE, motivo = "sin secuencia valida")))
    llamar_muestra(ids[i], alinear(seqs[i], ref_aln), seqs[i], rg, ref_aln, orfs_all[[rg]], NULL)
  })
  message("Referencias ", rg, ": ", length(ids), " (FIP=", sum(g_en == "FIP"), ", Enteric=", sum(g_en == "Enteric"),
          ", no especificadas=", sum(g_en == "No se especifica"), ")")
}

# ---- 7. NIVEL PACIENTE ----------------------------------------------
pac    <- datos %>% distinct(paciente, Grupo)
info_m <- datos %>% select(`Codigo interno`, paciente, Grupo)
noSyn  <- c("no sinónima", "stop", "pérdida inicio/stop")
indel_t <- c("indel en marco", "frameshift")
marcar <- function(orf, ppos, aa_ref, aa_alt, tipo) case_when(
  orf == "S" & !is.na(ppos) & ppos == 1058 + desfase_marcadores & aa_ref %in% "M" & aa_alt %in% "L" ~ "M1058L",
  orf == "S" & !is.na(ppos) & ppos == 1060 + desfase_marcadores & aa_ref %in% "S" & aa_alt %in% "A" ~ "S1060A",
  orf == "S" & !is.na(ppos) & !is.na(ventana_clivaje[1]) & ppos >= ventana_clivaje[1] & ppos <= ventana_clivaje[2] ~ "motivo de clivaje S1/S2",
  tipo %in% c("stop", "frameshift") & orf %in% c("3C", "7A", "7B") ~ "posible truncación",
  TRUE ~ NA_character_)
moda <- function(x) { x <- x[!is.na(x)]; if (!length(x)) NA_character_ else names(sort(table(x), decreasing = TRUE))[1] }

etiq_c <- function(evento, orf, cpos, ref, alt, region, refpos, len) case_when(
  evento == "sub" & !is.na(orf) ~ paste0(orf, ":c.", cpos, ref, ">", alt),
  evento == "sub" ~ paste0(region, ":nc.", refpos, ref, ">", alt),
  evento == "del" & !is.na(orf) ~ paste0(orf, ":c.", cpos, "_del", len, "nt"),
  evento == "ins" & !is.na(orf) ~ paste0(orf, ":c.", cpos, "_ins", len, "nt"),
  evento == "del" ~ paste0(region, ":nc.", refpos, "_del", len, "nt"),
  TRUE ~ paste0(region, ":nc.", refpos, "_ins", len, "nt"))

# ---------- 7a. NIVEL NUCLEOTIDICO (efecto individual de cada sustitucion) ----------
vars <- vars %>% left_join(info_m, by = "Codigo interno") %>% mutate(
  etiqueta_c = etiq_c(evento, orf, cpos, ref, alt, region, refpos, len),
  etiqueta_p = case_when(evento == "sub" & tipo %in% c("sinónima", noSyn) ~ paste0("p.", aa3[aa_ref], ppos, aa3[aa_alt]), TRUE ~ NA_character_),
  variante = paste0(region, "|", etiqueta_c),
  marcador = marcar(orf, ppos, aa_ref, aa_alt, tipo))

sit_pac <- sitios %>% left_join(info_m, by = "Codigo interno") %>% distinct(region, refpos, paciente, Grupo)
n_pac_region <- qc %>% filter(incluida) %>% distinct(region, paciente, Grupo) %>% count(region, Grupo, name = "n")

atrib <- vars %>% group_by(variante) %>%
  summarise(etiqueta_p = moda(etiqueta_p), tipo = moda(tipo), orf1 = dplyr::first(orf), ppos1 = dplyr::first(ppos),
            aa_ref1 = dplyr::first(aa_ref), aa_alt1 = dplyr::first(aa_alt), .groups = "drop") %>%
  mutate(marcador = marcar(orf1, ppos1, aa_ref1, aa_alt1, tipo)) %>% select(variante, etiqueta_p, tipo, marcador)   # marcador segun el tipo modal
portadores <- vars %>% distinct(variante, region, orf, etiqueta_c, refpos, evento, paciente, Grupo) %>% left_join(atrib, by = "variante")
resumen_nt <- portadores %>%
  group_by(variante, region, orf, etiqueta_c, etiqueta_p, refpos, evento, tipo, marcador) %>%
  summarise(PIF_port = sum(Grupo == "PIF"), Sano_port = sum(Grupo == "Sano infectado"), Total = n(), .groups = "drop") %>%
  rowwise() %>%
  mutate(PIF_den  = n_distinct(sit_pac$paciente[sit_pac$region == region & sit_pac$refpos == refpos & sit_pac$Grupo == "PIF"]),
         Sano_den = n_distinct(sit_pac$paciente[sit_pac$region == region & sit_pac$refpos == refpos & sit_pac$Grupo == "Sano infectado"])) %>%
  ungroup() %>%
  mutate(PIF_den = pmax(PIF_den, PIF_port), Sano_den = pmax(Sano_den, Sano_port),
         PIF_pct = round(100 * PIF_port / PIF_den, 1), Sano_pct = round(100 * Sano_port / Sano_den, 1))

# ---------- 7b. NIVEL AMINOACIDICO (cambio real por codon, en el contexto de cada muestra) ----------
orfs_tab <- bind_rows(orfs_all, .id = "region") %>% select(region, orf, a)
cv <- junta("codones") %>% left_join(info_m, by = "Codigo interno") %>%
  left_join(orfs_tab, by = c("region", "orf")) %>%
  mutate(etiqueta_p = paste0(orf, ":p.", aa3[aa_ref], ppos, aa3[aa_alt]), variante = paste0(region, "|", etiqueta_p),
         refpos = a + 3 * (ppos - 1), marcador = marcar(orf, ppos, aa_ref, aa_alt, tipo))
portadores_aa <- cv %>% distinct(variante, region, orf, etiqueta_p, ppos, refpos, tipo, marcador, paciente, Grupo)
den_aa <- junta("cod_det") %>% left_join(info_m, by = "Codigo interno") %>% distinct(region, orf, ppos, paciente, Grupo) %>%
  count(region, orf, ppos, Grupo) %>% pivot_wider(names_from = Grupo, values_from = n, values_fill = 0)
if (!"PIF" %in% names(den_aa)) den_aa$PIF <- 0L
if (!"Sano infectado" %in% names(den_aa)) den_aa$`Sano infectado` <- 0L
resumen_aa <- portadores_aa %>%
  group_by(variante, region, orf, etiqueta_p, ppos, refpos, tipo, marcador) %>%
  summarise(PIF_port = sum(Grupo == "PIF"), Sano_port = sum(Grupo == "Sano infectado"), Total = n(), .groups = "drop") %>%
  left_join(den_aa %>% dplyr::rename(PIF_den = PIF, Sano_den = `Sano infectado`), by = c("region", "orf", "ppos")) %>%
  mutate(PIF_den = pmax(PIF_den, PIF_port), Sano_den = pmax(Sano_den, Sano_port),
         PIF_pct = round(100 * PIF_port / PIF_den, 1), Sano_pct = round(100 * Sano_port / Sano_den, 1))

# ---- 8. ESTADISTICA --------------------------------------------------
fisher_or <- function(a, n1, c, n2) {          # a/n1 PIF; c/n2 Sano
  m <- matrix(c(a, n1 - a, c, n2 - c), 2, byrow = TRUE)
  p <- fisher.test(m)$p.value
  mm <- if (any(m == 0)) m + 0.5 else m          # Haldane-Anscombe
  or <- (mm[1,1] * mm[2,2]) / (mm[1,2] * mm[2,1])
  se <- sqrt(sum(1 / mm))
  c(OR = or, IC_inf = exp(log(or) - 1.96 * se), IC_sup = exp(log(or) + 1.96 * se), p = p)
}
# Quita variantes fijas, filtra >= min_portad portadores (M1058L y S1060A siempre se conservan), Fisher + FDR-BH por region
estadistica <- function(rv) {
  fijas <- rv %>% filter(PIF_pct >= 100 * frec_fija, Sano_pct >= 100 * frec_fija)
  pr <- rv %>% anti_join(fijas, by = "variante") %>%
    filter(Total >= min_portad | (!is.na(marcador) & marcador %in% c("M1058L", "S1060A")))
  if (!incluir_sinonimas) pr <- pr %>% filter(tipo != "sinónima")
  if (nrow(pr)) {
    est <- t(mapply(fisher_or, pr$PIF_port, pr$PIF_den, pr$Sano_port, pr$Sano_den))
    pr <- bind_cols(pr, as_tibble(est)) %>% group_by(region) %>% mutate(FDR_BH = p.adjust(p, "BH")) %>% ungroup() %>%
      mutate(across(c(OR, IC_inf, IC_sup), ~ round(.x, 2)), p = signif(p, 3), FDR_BH = signif(FDR_BH, 3)) %>% arrange(region, refpos)
  }
  list(principal = pr, fijas = fijas)
}
st_nt <- estadistica(resumen_nt); principal_nt <- st_nt$principal
st_aa <- estadistica(resumen_aa); principal_aa <- st_aa$principal

# longitud de proteina (traduccion reconstruida) para variantes con posible truncacion
tr_lista <- function(v) v %>% filter(!is.na(marcador), marcador == "posible truncación") %>%
  left_join(trunc, by = c("Codigo interno", "region", "orf")) %>%
  group_by(variante) %>% summarise(proteina_aa = paste(unique(long_prot), collapse = "/"), .groups = "drop")
tr_nt <- tr_lista(vars); tr_aa <- tr_lista(cv)
formato <- function(pr, tr, nivel) {
  if (!nrow(pr)) return(tibble())
  pr <- pr %>% left_join(tr, by = "variante")
  if (!"proteina_aa" %in% names(pr)) pr$proteina_aa <- NA_character_
  pr %>% transmute(Region = region, ORF = orf,
                   !!(if (nivel == "nt") "Variante_c" else "Posicion_aa") := if (nivel == "nt") etiqueta_c else ppos,
                   Variante_p = etiqueta_p, Tipo = tipo, Marcador = marcador, Proteina_aa_si_trunca = proteina_aa,
                   PIF = paste0(PIF_port, "/", PIF_den, " (", PIF_pct, "%)"),
                   Sano = paste0(Sano_port, "/", Sano_den, " (", Sano_pct, "%)"),
                   OR, IC95_inf = IC_inf, IC95_sup = IC_sup, p_crudo = p, FDR_BH_por_region = FDR_BH)
}
poli_nt <- formato(principal_nt, tr_nt, "nt")   # Variante_p = efecto de la sustitucion SOLA sobre el codon de referencia
poli_aa <- formato(principal_aa, tr_aa, "aa")   # cambio real por codon (en contexto)

# test agregado por region: pacientes con >=1 variante no sinonima/indel de las tablas principales
carr <- bind_rows(
  portadores_aa %>% semi_join(principal_aa %>% select(variante), by = "variante") %>% filter(tipo %in% noSyn) %>% select(region, paciente, Grupo, variante),
  portadores    %>% semi_join(principal_nt %>% select(variante), by = "variante") %>% filter(tipo %in% indel_t) %>% select(region, paciente, Grupo, variante))
resumen_gen <- map_dfr(names(regiones), function(rg) {
  pn <- n_pac_region %>% filter(region == rg)
  nP <- pn$n[pn$Grupo == "PIF"]; nS <- pn$n[pn$Grupo == "Sano infectado"]
  nP <- ifelse(length(nP), nP, 0L); nS <- ifelse(length(nS), nS, 0L)
  vt <- carr %>% filter(region == rg)
  a <- n_distinct(vt$paciente[vt$Grupo == "PIF"]); c <- n_distinct(vt$paciente[vt$Grupo == "Sano infectado"])
  tt <- if (nP >= 3 && nS >= 3) fisher_or(a, nP, c, nS) else rep(NA_real_, 4)
  if (nP < 3 || nS < 3) message("AVISO: region ", rg, " tiene <3 pacientes validos por grupo (PIF=", nP, ", Sano=", nS, ")")
  # pi (pares de pacientes; solo sitios A/C/G/T en ambos; sin gaps ni ambiguos)
  s <- sitios %>% filter(region == rg, base %in% c("A","C","G","T")) %>% left_join(info_m, by = "Codigo interno") %>%
    distinct(paciente, refpos, .keep_all = TRUE)
  ids <- unique(s$paciente); pid <- c()
  if (length(ids) >= 2) for (x in combn(ids, 2, simplify = FALSE)) {
    z <- inner_join(s %>% filter(paciente == x[1]), s %>% filter(paciente == x[2]), by = "refpos")
    if (nrow(z) > 0) pid <- c(pid, mean(z$base.x != z$base.y))
  }
  tibble(Region = rg, n_PIF = nP, n_Sano = nS,
         dif_fijas_nt_vs_UU7 = sum(st_nt$fijas$region == rg), dif_fijas_aa_vs_UU7 = sum(st_aa$fijas$region == rg),
         variantes_principal_nt = sum(principal_nt$region == rg), variantes_principal_aa = sum(principal_aa$region == rg),
         pac_PIF_ge1_noSin = a, pac_Sano_ge1_noSin = c,
         OR_agregado = round(tt[1], 2), IC_inf = round(tt[2], 2), IC_sup = round(tt[3], 2), p_Fisher = signif(tt[4], 3),
         pi_aprox = if (length(pid)) signif(mean(pid), 3) else NA, nota = "n pequeño: baja potencia estadística; dN/dS omitido")
})

# ---- 8b. COMPARACION DE LAS VARIANTES DEL ESTUDIO CON REFERENCIAS FIP vs Enteric -------
junta_r <- function(campo) bind_rows(map(ref_res, ~ bind_rows(map(.x, campo))))
info_r  <- bind_rows(ref_info)
info_g  <- info_r %>% select(`Codigo interno`, region, grupo_ref)
qc_ref  <- junta_r("qc") %>% left_join(info_r, by = c("Codigo interno", "region"))
vr <- junta_r("variantes") %>% left_join(info_g, by = c("Codigo interno", "region")) %>%
  mutate(variante = paste0(region, "|", etiq_c(evento, orf, cpos, ref, alt, region, refpos, len)))
cr <- junta_r("codones") %>% left_join(info_g, by = c("Codigo interno", "region")) %>%
  mutate(variante = paste0(region, "|", orf, ":p.", aa3[aa_ref], ppos, aa3[aa_alt]))
carr_r_nt <- vr %>% distinct(variante, `Codigo interno`, grupo_ref)
carr_r_aa <- cr %>% distinct(variante, `Codigo interno`, grupo_ref)
den_r_nt  <- junta_r("sitios")  %>% left_join(info_g, by = c("Codigo interno", "region")) %>% distinct(region, refpos, `Codigo interno`, grupo_ref)
den_r_aa  <- junta_r("cod_det") %>% left_join(info_g, by = c("Codigo interno", "region")) %>% distinct(region, orf, ppos, `Codigo interno`, grupo_ref)

grp_ref <- c("FIP", "Enteric", "No se especifica")
fmt <- function(k, n) paste0(k, "/", n, " (", ifelse(n > 0, round(100 * k / n, 1), NA), "%)")
tab_ref <- function(pr, carr_r, den_r, claves, nivel) {
  if (!nrow(pr)) return(tibble())
  num <- carr_r %>% count(variante, grupo_ref) %>% pivot_wider(names_from = grupo_ref, values_from = n, values_fill = 0)
  den <- den_r %>% count(across(all_of(c(claves, "grupo_ref")))) %>%
    pivot_wider(names_from = grupo_ref, values_from = n, values_fill = 0, names_prefix = "den_")
  for (g in grp_ref) { if (!g %in% names(num)) num[[g]] <- 0L; if (!paste0("den_", g) %in% names(den)) den[[paste0("den_", g)]] <- 0L }
  x <- pr %>% left_join(num, by = "variante") %>% left_join(den, by = claves)
  for (g in grp_ref) {
    x[[g]] <- replace_na(x[[g]], 0L)
    x[[paste0("den_", g)]] <- pmax(replace_na(x[[paste0("den_", g)]], 0L), x[[g]])
  }
  x %>% mutate(
    p_FIP_vs_Enteric = map2_dbl(seq_len(n()), seq_len(n()), function(i, j)
      if (den_FIP[i] > 0 && den_Enteric[i] > 0)
        fisher.test(matrix(c(FIP[i], den_FIP[i] - FIP[i], Enteric[i], den_Enteric[i] - Enteric[i]), 2, byrow = TRUE))$p.value else NA_real_),
    Presente_en_referencias = case_when(FIP + Enteric + `No se especifica` == 0 ~ "solo en secuencias del estudio",
                                        FIP > 0 & Enteric > 0 ~ "en FIP y Enteric", FIP > 0 ~ "solo en FIP",
                                        Enteric > 0 ~ "solo en Enteric", TRUE ~ "solo en no especificadas")) %>%
    transmute(Nivel = nivel, Region = region, ORF = orf, Variante = if (nivel == "nucleótido") etiqueta_c else etiqueta_p,
              Tipo = tipo, Marcador = marcador,
              Estudio_PIF = fmt(PIF_port, PIF_den), Estudio_Sano = fmt(Sano_port, Sano_den),
              Ref_FIP = fmt(FIP, den_FIP), Ref_Enteric = fmt(Enteric, den_Enteric),
              Ref_NoEspecificada = fmt(`No se especifica`, `den_No se especifica`),
              Presente_en_referencias, p_exploratorio_FIP_vs_Enteric = signif(p_FIP_vs_Enteric, 3))
}
validacion <- bind_rows(tab_ref(principal_aa, carr_r_aa, den_r_aa, c("region", "orf", "ppos"), "aminoácido"),
                        tab_ref(principal_nt, carr_r_nt, den_r_nt, c("region", "refpos"), "nucleótido"))
qc_ref_out <- qc_ref %>% select(any_of(c("Codigo interno", "region", "grupo_ref", "NAME", "COUNTRY", "incluida", "motivo", "largo",
                                         "ref_inicio", "ref_fin", "identidad", "cobertura", "pct_ambiguas", "gaps")))

# ---- 9. QC, TRUNCACIONES, AMBIGUOS y EXCEL ----------------------------
qc_out <- qc %>% select(any_of(c("Codigo interno","paciente","Grupo","region","incluida","motivo","largo","ref_inicio","ref_fin",
                                 "identidad","cobertura","pct_ambiguas","gaps","stops_marco_directo",
                                 "revision_identidad","revision_cobertura")))
qc_resumen <- qc %>% count(region, Grupo, motivo, name = "n") %>% arrange(region, Grupo)
amb_out <- amb %>% left_join(info_m, by = "Codigo interno")
trunc_out <- trunc %>% left_join(info_m, by = "Codigo interno") %>% arrange(desc(truncada), region, orf)
trunc_pac <- trunc %>%
  left_join(info_m, by = "Codigo interno") %>%
  filter(!is.na(truncada)) %>%
  group_by(orf, paciente, Grupo) %>%
  summarise(trunc = any(truncada), .groups = "drop")

trunc_resumen <- trunc_pac %>%
  group_by(orf, Grupo) %>%
  summarise(n = n(), truncados = sum(trunc), .groups = "drop") %>%
  pivot_wider(names_from = Grupo, values_from = c(n, truncados), values_fill = 0) %>%
  rowwise() %>%
  mutate(
    pct_PIF  = round(100 * truncados_PIF / n_PIF, 1),
    pct_Sano = round(100 * `truncados_Sano infectado` / `n_Sano infectado`, 1),
    p_Fisher = signif(fisher.test(matrix(c(
      truncados_PIF, n_PIF - truncados_PIF,
      `truncados_Sano infectado`, `n_Sano infectado` - `truncados_Sano infectado`),
      2, byrow = TRUE))$p.value, 3)) %>%
  ungroup()
wb <- createWorkbook()
for (h in list(list("Polimorfismos", poli_nt), list("Polimorfismos_aa", poli_aa), list("Resumen_por_gen", resumen_gen),
               list("QC", qc_out), list("Ambiguos_reales", amb_out), list("Truncaciones", trunc_out),
               list("Truncaciones_resumen", trunc_resumen),   
               list("Validacion_referencias", validacion), list("QC_referencias", qc_ref_out))) {
  addWorksheet(wb, h[[1]]); writeData(wb, h[[1]], h[[2]]); setColWidths(wb, h[[1]], cols = 1:30, widths = "auto")
}
writeData(wb, "QC", qc_resumen, startCol = ncol(qc_out) + 2)
saveWorkbook(wb, file.path(dir_salida, "resultados_FCoV.xlsx"), overwrite = TRUE)

# ---- 10. FIGURAS (paleta Okabe-Ito, 300 dpi, PNG) ----------------------
col_grupo <- c(PIF = "#D55E00", `Sano infectado` = "#0072B2")
col_tipo  <- c(`sinónima` = "#009E73", `no sinónima` = "#E69F00", stop = "#D55E00", `pérdida inicio/stop` = "#CC79A7",
               `indel en marco` = "#56B4E9", frameshift = "#000000", `no codificante` = "#999999")
if (nrow(carr) > 0) {            # heatmap: variantes que cambian la proteina (nivel aa) + indels, de las tablas principales
  mat <- carr %>% distinct(paciente, variante) %>% mutate(v = 1) %>% pivot_wider(names_from = variante, values_from = v, values_fill = 0)
  todos <- pac %>% filter(paciente %in% unique(qc$paciente[qc$incluida]))
  mat <- todos %>% left_join(mat, by = "paciente") %>% mutate(across(-c(paciente, Grupo), ~ replace_na(.x, 0)))
  M <- as.matrix(mat %>% select(-paciente, -Grupo)); rownames(M) <- mat$paciente
  ann <- data.frame(Grupo = mat$Grupo, row.names = mat$paciente)
  tipos <- bind_rows(principal_aa %>% transmute(v = variante, Tipo = tipo), principal_nt %>% filter(tipo %in% indel_t) %>% transmute(v = variante, Tipo = tipo))
  annc <- data.frame(Tipo = tipos$Tipo[match(colnames(M), tipos$v)], row.names = colnames(M))
  png(file.path(dir_salida, "heatmap_paciente_mutacion.png"), width = 3000, height = 2400, res = 300)
  pheatmap(M, color = c("grey92", "#0072B2"), legend = FALSE, annotation_row = ann, annotation_col = annc,
           annotation_colors = list(Grupo = col_grupo, Tipo = col_tipo[names(col_tipo) %in% annc$Tipo]),
           cluster_rows = nrow(M) > 1 && ncol(M) > 1, cluster_cols = ncol(M) > 1, fontsize = 8,
           border_color = NA, show_colnames = ncol(M) <= 60)
  dev.off()
}
mp <- bind_rows(principal_aa %>% select(region, tipo, refpos, PIF_pct, Sano_pct),
                principal_nt %>% filter(tipo %in% indel_t) %>% select(region, tipo, refpos, PIF_pct, Sano_pct)) %>%
  pivot_longer(c(PIF_pct, Sano_pct), names_to = "Grupo", values_to = "pct") %>%
  mutate(Grupo = recode(Grupo, PIF_pct = "PIF", Sano_pct = "Sano infectado"))
if (nrow(mp) > 0) {
  g <- ggplot(mp, aes(refpos, pct, color = tipo, shape = Grupo)) + geom_segment(aes(xend = refpos, yend = 0), alpha = .4) +
    geom_point(size = 2.5) + facet_wrap(~ region, scales = "free_x", ncol = 1) +
    scale_color_manual(values = col_tipo) + labs(x = "Posición en la referencia UU7 (nt)", y = "% de pacientes portadores", color = "Tipo") +
    theme_bw(base_size = 11)
  ggsave(file.path(dir_salida, "mapa_posiciones_mutadas.png"), g, width = 9, height = 8, dpi = 300)
} else message("No hay variantes en las tablas principales: no se generan figuras.")

writeLines(capture.output(sessionInfo()), file.path(dir_salida, "sessionInfo.txt"))
message("Listo. Resultados en: ", normalizePath(dir_salida))
