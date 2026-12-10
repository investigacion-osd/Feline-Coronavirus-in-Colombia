# Análisis de secuencias de coronavirus felino (FCoV) en Colombia

Scripts del análisis de polimorfismos (PIF vs sano infectado, referencia UU7)
y del árbol filogenético concatenado de cuatro regiones del FCoV:
sitio de clivaje de furina (S1/S2), dominio de fusión parcial del gen S,
gen 3c y región 7ab.

## Estructura

```
scripts/
├── R/
│   ├── 01_exportar_fasta_por_region.R   Excel -> un FASTA por región
│   ├── 02_recorte_ORF_3C_7AB.R          recorte de 3C, 7A y 7B al ORF de UU7
│   └── 03_polimorfismos_PIF_vs_sano.R   variantes, estadística, tablas y figuras
└── python/
    └── concatenar_alineamientos_FCoV.py concatenación de los 4 alineamientos
```

## Flujo de trabajo

1. `01_exportar_fasta_por_region.R`: genera `fasta/secuencias_<región>.fasta`.
2. Alineamiento de cada región con MUSCLE 5 e inspección en MEGA12
   (fuera de este repositorio).
3. `concatenar_alineamientos_FCoV.py`: une los alineamientos en el orden
   clivaje, fusión, 3c, 7ab y genera `concat.fasta`, `partitions.txt` y
   `reporte_concat.txt`. Árboles de máxima verosimilitud en MEGA12.
4. `02_recorte_ORF_3C_7AB.R` (opcional): FASTA recortados al ORF para
   alinear en Geneious.
5. `03_polimorfismos_PIF_vs_sano.R`: lee el Excel directamente y genera
   `resultados/resultados_FCoV.xlsx`, figuras y `sessionInfo.txt`.

## Datos de entrada (no incluidos)

`data/Sec_PIF.xlsx` contiene secuencias y códigos de pacientes, por lo que
no se publica. Estructura esperada:

- **Hoja1:** columnas `Codigo interno`, `Grupo` (PIF / Sano infectado),
  `S1 (1058-1060)`, `S2 (Sitio clivaje S1/S2)`, `3C`, `7AB`.
- **Hojas de referencia** `Secuencias ref S1`, `S2`, `3C`, `7AB`: columnas
  `NAME`, `ACCESSION`, `GROUP`, `FASTA` (y `COUNTRY`, opcional).
- **ORF_UU7** (opcional): `NAME`, `FASTA` con los ORF de UU7.

Para reproducir el análisis, coloca el Excel en `data/` y ejecuta cada
script desde la raíz del repositorio.

## Requisitos

- R [__] con `readxl`, `openxlsx`, `tidyverse`, `pheatmap`, `Biostrings`
  y `pwalign` (los scripts instalan lo que falte).
- Python [__] y Biopython [__] (`pip install biopython`).
- Las versiones usadas en R quedan registradas en `resultados/sessionInfo.txt`.

## Declaración de asistencia

Los scripts se desarrollaron con la asistencia de Claude (Anthropic) y
fueron revisados y verificados por la autora, quien asume la responsabilidad
del contenido.

## Licencia

Código: MIT (ver archivo LICENSE). Datos: no incluidos

## Cita

Giraldo Martínez, L. A. (2026). Scripts de análisis de polimorfismos y filogenia concatenada de coronavirus felino (FCoV) en Colombia (v1.0.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25072143
