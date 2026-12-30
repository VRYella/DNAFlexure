"""Sequence-logo utilities for DNAflexure.

Aligned DNA sequences are summarized with per-position information content (bits).
Ambiguous/non-ACGT symbols are excluded independently at each position.
"""
from __future__ import annotations
from collections import Counter
import io
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

BASE_COLORS = {"A":"#168A45", "C":"#2864B4", "G":"#D69A16", "T":"#C43D4B"}

def parse_sequence_text(text: str):
    """Parse FASTA or one-sequence-per-line plain text without Biopython."""
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not any(line.startswith(">") for line in lines):
        return [(f"Sequence_{i+1}", "".join(line.split()).upper()) for i,line in enumerate(lines)]
    records, name, chunks = [], None, []
    def flush():
        nonlocal chunks, name
        seq = "".join(chunks).upper().replace(" ", "").replace("\t", "")
        if seq:
            records.append((name or f"Sequence_{len(records)+1}", seq))
        chunks = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line: continue
        if line.startswith(">"):
            flush(); name = line[1:].strip() or f"Sequence_{len(records)+1}"
        else:
            chunks.append("".join(line.split()))
    flush()
    return records

def frequency_matrix(sequences):
    if not sequences: raise ValueError("No sequences were supplied.")
    lengths = {len(s) for s in sequences}
    if len(lengths) != 1:
        raise ValueError("Sequences must be aligned and have equal lengths. Select a common region or align them first.")
    L = lengths.pop()
    arr = np.zeros((L,4), dtype=float)
    coverage = np.zeros(L, dtype=int)
    for i in range(L):
        c = Counter(s[i] for s in sequences if s[i] in "ACGT")
        n = sum(c.values()); coverage[i] = n
        if n: arr[i] = [c[b]/n for b in "ACGT"]
    return pd.DataFrame(arr, columns=list("ACGT")), coverage

def information_matrix(sequences, small_sample_correction=True):
    freq, coverage = frequency_matrix(sequences)
    p = freq.to_numpy()
    entropy = np.zeros(len(p))
    for i,row in enumerate(p):
        nz = row[row > 0]
        entropy[i] = -(nz*np.log2(nz)).sum()
    # DNA alphabet: maximum information is 2 bits.
    info = np.maximum(0.0, 2.0-entropy)
    if small_sample_correction:
        n = np.maximum(coverage,1)
        correction = 3.0/(2.0*np.log(2.0)*n)
        info = np.maximum(0.0, info-correction)
    heights = p * info[:,None]
    heights[coverage == 0] = 0
    return pd.DataFrame(heights, columns=list("ACGT")), coverage

def make_logo_figure(sequences, title, start=1, end=None, logo_type="Information content", small_sample_correction=True, font="Arial"):
    if not sequences: raise ValueError("No valid sequences remain.")
    L = len(sequences[0]); end = L if end is None else end
    if start < 1 or end < start or end > L: raise ValueError(f"Region must be within 1–{L} (1-based inclusive).")
    sliced = [s[start-1:end] for s in sequences]
    if logo_type == "Information content":
        matrix, coverage = information_matrix(sliced, small_sample_correction=small_sample_correction)
        ylabel = "Information (bits)"
    else:
        matrix, coverage = frequency_matrix(sliced)
        ylabel = "Nucleotide frequency"
    import logomaker
    fig, ax = plt.subplots(figsize=(max(10, len(sliced[0])*0.19), 4.8), constrained_layout=True)
    fig.patch.set_facecolor("white"); ax.set_facecolor("white")
    logo = logomaker.Logo(matrix, ax=ax, color_scheme=BASE_COLORS, font_name="Arial", width=0.92)
    ax.set_title(title, loc="left", fontsize=17, fontweight="bold", pad=14, color="#172033")
    ax.set_xlabel("Position in selected region (nt)", fontsize=12, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=12, fontweight="bold")
    ax.set_xlim(-0.5, len(sliced[0])-0.5)
    if logo_type == "Information content": ax.set_ylim(0, 2.05)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#64748b")
    ax.tick_params(labelsize=9)
    ax.grid(axis="y", linestyle=":", alpha=.28)
    ax.text(.995,.98,f"n = {len(sliced):,} sequences  |  {start}–{end} nt",
            transform=ax.transAxes,ha="right",va="top",fontsize=9,color="#64748b")
    return fig, matrix, coverage
