#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
concatenar_alineamientos_FCoV.py

Concatena alineamientos múltiples (FASTA) de cuatro regiones del genoma del
coronavirus felino (FCoV) para análisis filogenético concatenado.

Regiones (en orden genómico):
    1. Sitio de clivaje de furina (S1/S2)  -> s2-nov.fasta
    2. Dominio de fusión parcial (gen S)   -> s1-nov.fasta
    3. Gen 3c                              -> 3c-nov.fasta
    4. Región 7ab                          -> 7ab-nov.fasta

Procedimiento:
    - Las secuencias se emparejan por identificador (idéntico entre archivos).
    - Se corrige el identificador de la cepa UU7, que difería entre archivos.
    - Se incluyen las muestras con al menos MIN_FRAGMENTOS regiones; las
      regiones faltantes se rellenan con gaps ("-").
    - Se verifica que cada alineamiento tenga longitud uniforme.

Salidas:
    concat.fasta         alineamiento concatenado
    partitions.txt       límites de cada región (formato RAxML / IQ-TREE -p)
    reporte_concat.txt   muestras incluidas/excluidas y regiones faltantes

Requisitos: Python >= 3.8, Biopython (pip install biopython)

Uso:
    python concatenar_alineamientos_FCoV.py

Nota de transparencia: este script fue desarrollado con la asistencia de
Claude (Anthropic) y revisado y verificado por la autora.
"""

import sys
from Bio import AlignIO

# ----------------------------- Configuración -----------------------------
# Orden = orden de concatenación (orden genómico).
ARCHIVOS = {
    "cleavage": "s2-nov.fasta",   # sitio de clivaje de furina (S1/S2)
    "fusion":   "s1-nov.fasta",   # dominio de fusión parcial (gen S)
    "3c":       "3c-nov.fasta",   # gen 3c
    "7ab":      "7ab-nov.fasta",  # región 7ab
}

MIN_FRAGMENTOS = 3  # mínimo de regiones por muestra para incluirla

# Correcciones de identificadores: {region: {nombre_original: nombre_correcto}}
RENOMBRAR = {
    "cleavage": {"FJ938053.1_Enteric": "FJ938053.1_Enteric_UU7"},
}

SALIDA_FASTA = "concat.fasta"
SALIDA_PART = "partitions.txt"
SALIDA_REPORTE = "reporte_concat.txt"
# -------------------------------------------------------------------------


def leer_alineamiento(ruta):
    """Lee un FASTA alineado y devuelve {id: secuencia en mayúsculas}."""
    aln = AlignIO.read(ruta, "fasta")  # falla si las longitudes difieren
    seqs = {}
    for rec in aln:
        if rec.id in seqs:
            sys.exit(f"ERROR: identificador duplicado '{rec.id}' en {ruta}")
        seqs[rec.id] = str(rec.seq).upper()
    return seqs, aln.get_alignment_length()


def main():
    alns, largos = {}, {}
    for region, ruta in ARCHIVOS.items():
        seqs, largo = leer_alineamiento(ruta)
        for viejo, nuevo in RENOMBRAR.get(region, {}).items():
            if viejo in seqs:
                seqs[nuevo] = seqs.pop(viejo)
        alns[region], largos[region] = seqs, largo
        print(f"{region:9s} {ruta:14s} {len(seqs):3d} secuencias, {largo} pb")

    ids = sorted(set().union(*[set(a) for a in alns.values()]))
    incluidas, excluidas = [], []
    for i in ids:
        presentes = [r for r in ARCHIVOS if i in alns[r]]
        faltan = [r for r in ARCHIVOS if i not in alns[r]]
        (incluidas if len(presentes) >= MIN_FRAGMENTOS else excluidas).append(
            (i, presentes, faltan)
        )

    # Alineamiento concatenado
    with open(SALIDA_FASTA, "w") as out:
        for i, _, _ in incluidas:
            seq = "".join(
                alns[r].get(i, "-" * largos[r]) for r in ARCHIVOS
            )
            out.write(f">{i}\n{seq}\n")

    # Particiones
    inicio = 1
    with open(SALIDA_PART, "w") as part:
        for r in ARCHIVOS:
            fin = inicio + largos[r] - 1
            part.write(f"DNA, {r} = {inicio}-{fin}\n")
            inicio = fin + 1
    total = inicio - 1

    # Reporte
    with open(SALIDA_REPORTE, "w") as rep:
        rep.write(f"Regiones (orden): {', '.join(ARCHIVOS)}\n")
        rep.write(f"Longitud total: {total} pb\n")
        rep.write(f"Mínimo de regiones por muestra: {MIN_FRAGMENTOS}\n\n")
        rep.write(f"Incluidas: {len(incluidas)}\n")
        for i, _, faltan in incluidas:
            if faltan:
                rep.write(f"  {i}  (sin: {', '.join(faltan)})\n")
        rep.write(f"\nExcluidas: {len(excluidas)}\n")
        for i, presentes, _ in excluidas:
            rep.write(f"  {i}  (solo: {', '.join(presentes)})\n")

    print(f"\nConcatenado: {len(incluidas)} secuencias x {total} pb")
    print(f"Excluidas (< {MIN_FRAGMENTOS} regiones): {len(excluidas)}")
    print(f"Archivos generados: {SALIDA_FASTA}, {SALIDA_PART}, {SALIDA_REPORTE}")


if __name__ == "__main__":
    main()
