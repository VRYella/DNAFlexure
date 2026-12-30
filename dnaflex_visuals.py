"""DNAflexure visualisation, sequence-logo and publication-export functions."""
from __future__ import annotations
import io, zipfile, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
import plotly.graph_objects as go
from scipy import stats
from dnaflex_analysis import REGISTRY, profile_sequence, positional_two_group, bh_adjust, available_descriptors
from ui_config import (COLOR_INK as INK, COLOR_MUTED as MUTED, COLOR_GRID as GRID, COLOR_A as DATASET_A, COLOR_B as DATASET_B, COLOR_DIFFERENCE as DIFF, COLOR_MEAN, COLOR_BAND, MODE_COLORS, BASE_COLORS)

plt.rcParams["font.family"] = "sans-serif"

plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]

BASES = "ACGT"

def frequency_matrix(sequences):
    """Vectorized A/C/G/T position frequencies for equal-length alignments."""
    if not sequences: raise ValueError("No sequences supplied for logo.")
    if len({len(x) for x in sequences}) != 1: raise ValueError("Sequence logos require equal-length aligned sequences.")
    encoded = np.frombuffer("".join(sequences).upper().replace("U", "T").encode("ascii"), dtype=np.uint8).reshape(len(sequences), len(sequences[0]))
    codes = np.full(encoded.shape, 255, dtype=np.uint8)
    for i, base in enumerate(b"ACGT"): codes[encoded == base] = i
    valid = codes < 4
    counts = np.stack([(codes == i).sum(axis=0) for i in range(4)], axis=1).astype(float)
    totals = valid.sum(axis=0)
    freq = np.divide(counts, totals[:, None], out=np.zeros_like(counts), where=totals[:, None] > 0)
    return pd.DataFrame(freq, columns=list(BASES))

def difference_matrix(sequences_a,sequences_b):
    return frequency_matrix(sequences_b)-frequency_matrix(sequences_a)

def logo_figure(sequences,title,difference=None,font="sans-serif",start=1,end=None):
    """Draw frequency or signed B-A nucleotide logo for an aligned position range."""
    if difference is None:
        matrix=frequency_matrix(sequences)
        mode="frequency"
    else:
        matrix=pd.DataFrame(difference).loc[:,list(BASES)]
        mode="difference"
    L=len(matrix)
    start=max(1,int(start))
    end=L if end is None else min(L,int(end))
    if end<start: raise ValueError("Logo end position must be >= start position.")
    matrix=matrix.iloc[start-1:end]
    n=len(matrix)
    fig_width=max(8.0,min(22.0,0.19*n+2.0))
    fig,ax=plt.subplots(figsize=(fig_width,3.9),dpi=150)
    ax.set_facecolor("white")
    if mode=="frequency":
        for ix,(_,row) in enumerate(matrix.iterrows(),start=start):
            y=0.0
            for base in sorted(BASES,key=lambda b:row[b]):
                h=float(row[base])
                if h<=0: continue
                ax.add_patch(Rectangle((ix-.36,y),.72,h,facecolor=BASE_COLORS[base],
                                       edgecolor="white",linewidth=.35))
                if h>=.13:
                    ax.text(ix,y+h/2,base,ha="center",va="center",color="white",
                            fontfamily="sans-serif",fontweight="bold",fontsize=max(5,min(11,5+7*h)))
                y+=h
        ax.set_ylim(0,1.04)
        ax.set_ylabel("Nucleotide frequency",fontsize=12,fontweight="bold")
    else:
        max_abs=float(np.nanmax(np.abs(matrix.to_numpy()))) if matrix.size else 0.0
        lim=max(max_abs*1.18,.05)
        offsets={"A":-.30,"C":-.10,"G":.10,"T":.30}
        for ix,(_,row) in enumerate(matrix.iterrows(),start=start):
            for base in BASES:
                v=float(row[base])
                if not np.isfinite(v) or abs(v)<.012: continue
                x=ix+offsets[base]
                ax.bar(x,v,width=.19,color=BASE_COLORS[base],edgecolor="white",linewidth=.25)
                if abs(v)>=.055:
                    ax.text(x,v/2,base,ha="center",va="center",color="white",
                            fontfamily="sans-serif",fontweight="bold",fontsize=7)
        ax.axhline(0,color="#263449",linewidth=1.2)
        ax.set_ylim(-lim,lim)
        ax.set_ylabel("Frequency difference (B − A)",fontsize=12,fontweight="bold")
    ax.set_title(title,loc="left",fontsize=14,fontweight="bold",color="#172033",pad=10,fontfamily=font)
    ax.set_xlabel("Aligned sequence position (nt)",fontsize=12,fontweight="bold",fontfamily=font)
    tick_step=max(1,int(np.ceil(n/18)))
    ticks=list(range(start,end+1,tick_step))
    ax.set_xticks(ticks)
    ax.tick_params(axis="both",labelsize=9,width=1.0,length=4)
    ax.grid(axis="y",color="#E6EBF1",linewidth=.6)
    ax.set_axisbelow(True)
    for side in ("top","right"):
        ax.spines[side].set_visible(False)
    for side in ("left","bottom"):
        ax.spines[side].set_color("#344256")
        ax.spines[side].set_linewidth(1.0)
    fig.tight_layout()
    return fig

PALETTE = {"Bending": MODE_COLORS["Bending"], "Twisting": MODE_COLORS["Twisting"], "Stretching": MODE_COLORS["Stretching"]}

def set_publication_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 11,
        "axes.titlesize": 13,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "axes.labelweight": "semibold",
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "legend.fontsize": 9,
        "axes.linewidth": 0.9,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })

def _clean_axes(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(INK)
    ax.spines["bottom"].set_color(INK)
    ax.tick_params(colors=INK, length=3)
    ax.grid(axis="y", color=GRID, linewidth=0.55, alpha=0.8)
    ax.set_axisbelow(True)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=7, integer=True))

def _save_formats(fig, stem: Path, dpi=600, formats=("pdf", "svg", "png", "tif")):
    stem.parent.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in formats:
        path = stem.with_suffix("." + ext)
        kwargs = {"bbox_inches": "tight", "facecolor": "white"}
        if ext in ("tif", "png"):
            kwargs["dpi"] = dpi
        if ext == "tif":
            kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(path, **kwargs)
        paths.append(path)
    return paths

def fig_to_bytes(fig, fmt="png", dpi=600):
    buf = io.BytesIO()
    fig.savefig(buf, format=fmt, dpi=dpi, bbox_inches="tight", facecolor="white")
    return buf.getvalue()

def polish_plotly(fig, height=390):
    """Apply the shared editorial Plotly style to every interactive figure."""
    fig.update_layout(template="plotly_white", height=height,
        font=dict(family="DM Sans, Arial, sans-serif", size=13, color=INK),
        title=dict(font=dict(family="Manrope, Arial, sans-serif", size=18, color=INK), x=.015),
        paper_bgcolor="white", plot_bgcolor="white", hovermode="x unified",
        margin=dict(l=65,r=24,t=70,b=58),
        legend=dict(orientation="h",y=1.12,x=0,bgcolor="rgba(255,255,255,.9)"))
    fig.update_xaxes(title_font=dict(family="DM Sans, Arial, sans-serif"), tickfont=dict(family="DM Sans, Arial, sans-serif"),
        showline=True,linecolor=INK,linewidth=1.2,showgrid=False,zeroline=False,ticks="outside")
    fig.update_yaxes(title_font=dict(family="DM Sans, Arial, sans-serif"), tickfont=dict(family="DM Sans, Arial, sans-serif"),
        showline=True,linecolor=INK,linewidth=1.2,showgrid=True,gridcolor=GRID,gridwidth=.8,zeroline=False)
    return fig

def _axis_unit(meta):
    """Use the registry's unit string without descriptor-name special cases."""
    unit = str(meta.get("units", "Lookup value"))
    return "Arbitrary units (a.u.)" if unit.strip().lower() in {"a.u.", "au", "arbitrary units"} else unit

def profile_plot(positions, values, meta, sequence_name, output_stem=None):
    """Raw per-k-mer profile: points at exact k-mer midpoint coordinates."""
    set_publication_style()
    x = np.asarray(positions, dtype=float)
    y = np.asarray(values, dtype=float)
    valid = np.isfinite(x) & np.isfinite(y)
    color = PALETTE.get(meta.get("category", ""), "#4C566A")
    fig, ax = plt.subplots(figsize=(8.8, 4.8), constrained_layout=True)
    # The connected trace is a visual guide only; each marker is an observed
    # lookup-table assignment at the exact k-mer midpoint.
    ax.plot(x, y, color=color, linewidth=2.0, alpha=0.85, zorder=2)
    ax.scatter(x[valid], y[valid], s=7, color=color, edgecolors="none",
               alpha=0.88, rasterized=True, zorder=3)
    ax.set_title(meta["display_name"], loc="left", color=INK, pad=9)
    ax.set_xlabel("Sequence position (nt; k-mer midpoint, 1-based)")
    if x.size:
        ax.set_xlim(1, float(len(x) + int(meta["k"]) - 1))
    ax.set_ylabel(_axis_unit(meta))
    ax.text(1.0, 1.025, f"{sequence_name}  |  n = {int(valid.sum()):,} resolved k-mers",
            transform=ax.transAxes, ha="right", va="bottom", color=MUTED, fontsize=7.5)
    _clean_axes(ax)
    if not valid.any():
        ax.text(0.5, 0.5, "No resolved k-mers", transform=ax.transAxes,
                ha="center", va="center", color=MUTED)
    paths = _save_formats(fig, Path(output_stem)) if output_stem else []
    return fig, paths

def comparison_plot(positions, profiles_a, profiles_b, meta, output_stem=None,
                    label_a="Dataset A", label_b="Dataset B"):
    """Replicate-aware means/95% CIs plus an independent-group B-A effect panel."""
    set_publication_style()
    a = np.asarray(profiles_a, dtype=float)
    b = np.asarray(profiles_b, dtype=float)
    if a.ndim != 2 or b.ndim != 2 or a.shape[1] != b.shape[1]:
        raise ValueError("Replicate profiles must be 2D arrays with equal positional lengths.")
    x = np.asarray(positions, dtype=float)
    na = np.isfinite(a).sum(axis=0); nb = np.isfinite(b).sum(axis=0)
    ma = np.divide(np.nansum(a,axis=0),na,out=np.full(a.shape[1],np.nan),where=na>0)
    mb = np.divide(np.nansum(b,axis=0),nb,out=np.full(b.shape[1],np.nan),where=nb>0)
    va = np.nanvar(a,axis=0,ddof=1); vb = np.nanvar(b,axis=0,ddof=1)
    def mean_ci(mean,var,n):
        se=np.sqrt(np.divide(var,n,out=np.full_like(var,np.nan),where=n>0)); crit=stats.t.ppf(.975,np.maximum(n-1,1))
        return mean-crit*se,mean+crit*se
    la,ha=mean_ci(ma,va,na); lb,hb=mean_ci(mb,vb,nb)
    diff=mb-ma
    va_n=np.divide(va,na,out=np.full_like(va,np.nan),where=na>0)
    vb_n=np.divide(vb,nb,out=np.full_like(vb,np.nan),where=nb>0)
    se2=va_n+vb_n
    den=np.divide(va_n**2,na-1,out=np.zeros_like(va_n),where=na>1)+np.divide(vb_n**2,nb-1,out=np.zeros_like(vb_n),where=nb>1)
    df=se2**2/den; se=np.sqrt(se2); crit=stats.t.ppf(.975,df)
    dl,dh=diff-crit*se,diff+crit*se
    tstat=np.divide(diff,se,out=np.full_like(diff,np.nan),where=se>0); p=2*stats.t.sf(np.abs(tstat),df)
    invalid=(na<2)|(nb<2)|(se<=0); p[invalid]=np.nan; dl[invalid]=np.nan; dh[invalid]=np.nan
    q=bh_adjust(p)
    color = PALETTE.get(meta.get("category", ""), "#4C566A")
    fig, (ax, axd) = plt.subplots(2, 1, figsize=(8.8, 6.5), sharex=True,
                                  gridspec_kw={"height_ratios":[2.15,1]},
                                  constrained_layout=False)
    fig.subplots_adjust(left=0.17, right=0.98, top=0.84, bottom=0.12, hspace=0.32)
    # Replicate trajectories are shown faintly to reveal dispersion and outliers.
    for row in a:
        ax.plot(x, row, color=DATASET_A, linewidth=1.0, alpha=0.30, zorder=1)
    for row in b:
        ax.plot(x, row, color=DATASET_B, linewidth=1.0, alpha=0.30, zorder=1)
    if a.shape[0] >= 2:
        ax.fill_between(x, la, ha, color=DATASET_A, alpha=0.16, linewidth=0, label=f"{label_a} 95% CI")
    if b.shape[0] >= 2:
        ax.fill_between(x, lb, hb, color=DATASET_B, alpha=0.16, linewidth=0, label=f"{label_b} 95% CI")
    ax.plot(x, ma, color=DATASET_A, linewidth=2.5, label=f"{label_a} mean (n={a.shape[0]})", zorder=4)
    ax.plot(x, mb, color=DATASET_B, linewidth=2.5, label=f"{label_b} mean (n={b.shape[0]})", zorder=4)
    ax.set_ylabel(_axis_unit(meta))
    ax.set_title(meta["display_name"], loc="left", color=INK, pad=9)
    ax.legend(frameon=True, framealpha=0.88, facecolor="white", edgecolor="none",
              ncol=2, loc="upper right", columnspacing=1.0, handlelength=1.8)
    _clean_axes(ax)
    axd.axhline(0, color=INK, linewidth=0.8, linestyle=(0,(3,2)))
    axd.fill_between(x, dl, dh, color=DIFF, alpha=0.17, linewidth=0)
    axd.plot(x, diff, color=DIFF, linewidth=2.2, zorder=3)
    axd.set_ylabel(f"B − A\nΔ {_axis_unit(meta)}")
    axd.set_xlabel("Sequence position (nt; k-mer midpoint, 1-based)")
    if x.size:
        axd.set_xlim(1, float(len(x) + int(meta["k"]) - 1))
    _clean_axes(axd)
    if meta.get("display_name", "").startswith("Axial"):
        fig.text(0.17, 0.025, "* Unit reproduced from the supplied lookup metadata; verify the original table provenance before quantitative interpretation.",
                 ha="left", va="bottom", fontsize=6.5, color=MUTED)
    paths = _save_formats(fig, Path(output_stem)) if output_stem else []
    stats_out = {"mean_A":ma, "mean_B":mb, "difference_B_minus_A":diff,
                 "difference_ci_low":dl, "difference_ci_high":dh,
                 "p_value_Welch":p, "q_value_BH":q, "n_A":na, "n_B":nb}
    return fig, paths, stats_out

def overview_plot(sequence_label, profiles, registry, output_stem=None):
    """Five independent descriptor panels; no shared y scale or composite score."""
    set_publication_style()
    names = [n for n in registry if n in profiles]
    fig, axes = plt.subplots(len(names), 1, figsize=(8.8, 3.5*len(names)),
                             sharex=False, constrained_layout=False)
    fig.subplots_adjust(left=0.20, right=0.98, top=0.91, bottom=0.105, hspace=0.58)
    if len(names) == 1:
        axes = [axes]
    for ax, name in zip(axes, names):
        pos, val = profiles[name]
        meta = registry[name]
        valid = np.isfinite(val)
        c = PALETTE.get(meta.get("category", ""), "#4C566A")
        ax.plot(pos, val, color=c, linewidth=1.8, alpha=0.85)
        ax.scatter(np.asarray(pos)[valid], np.asarray(val)[valid], s=5, color=c,
                   edgecolors="none", rasterized=True)
        ax.set_title(meta["display_name"], loc="left", color=INK, pad=4, fontsize=9)
        ax.set_ylabel(_axis_unit(meta), fontsize=7.5)
        if len(pos):
            ax.set_xlim(1, float(len(pos) + int(meta["k"]) - 1))
        _clean_axes(ax)
    axes[-1].set_xlabel("Sequence position (nt; k-mer midpoint, 1-based)")
    if any(registry[n].get("display_name", "").startswith("Axial") for n in names):
        fig.text(0.20, 0.012, "* Stretching-stiffness unit is reproduced from supplied metadata; verify source provenance before quantitative interpretation.",
                 ha="left", va="bottom", fontsize=6.5, color=MUTED)
    fig.suptitle(f"DNAflexure sequence profiles · {sequence_label}", fontsize=11,
                 fontweight="bold", color=INK, y=0.99)
    paths = _save_formats(fig, Path(output_stem)) if output_stem else []
    return fig, paths

def base_layout(fig: go.Figure, title: str, y_title: str, height: int = 360) -> go.Figure:
    fig.update_layout(template="plotly_white", title=dict(text=title, font=dict(size=15, color=INK)),
        height=height, margin=dict(l=58, r=20, t=55, b=48),
        font=dict(family="Arial, sans-serif", size=13, color=INK),
        paper_bgcolor="white", plot_bgcolor="white", hovermode="x unified",
        xaxis=dict(title="Sequence position (nt; k-mer midpoint)", showline=True, linewidth=2, linecolor=INK,
                   mirror=False, showgrid=False, zeroline=False, ticks="outside", tickwidth=2),
        yaxis=dict(title=y_title, showline=True, linewidth=2, linecolor=INK,
                   gridcolor="#E8EDF3", zeroline=False, ticks="outside", tickwidth=2),
        legend=dict(orientation="h", y=1.12, x=0, font=dict(size=11)))
    return fig

def profile_figure(positions, values, title, y_title, color, label="Sequence"):
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=positions, y=values, mode="lines", name=label,
        line=dict(color=color, width=1.8), marker=dict(size=3.2, color=color), connectgaps=False,
        hovertemplate="Position: %{x:.1f} nt<br>Value: %{y:.4g}<extra></extra>"))
    return base_layout(fig, title, y_title)

def comparison_figure(pos, mean_a, mean_b, ci_a, ci_b, title, y_title, color, label_a="Dataset A", label_b="Dataset B"):
    fig = go.Figure()
    for mean, ci, label, shade in [(mean_a, ci_a, label_a, "rgba(22,133,216,0.13)"),
                                   (mean_b, ci_b, label_b, "rgba(229,44,145,0.13)")]:
        if ci is not None:
            lo, hi = ci
            fig.add_trace(go.Scatter(x=np.r_[pos, pos[::-1]], y=np.r_[hi, lo[::-1]],
                fill="toself", fillcolor=shade, line=dict(width=0), hoverinfo="skip", showlegend=False))
    fig.add_trace(go.Scatter(x=pos, y=mean_a, mode="lines", name=label_a,
        line=dict(color="#1685D8", width=1.9), connectgaps=False))
    fig.add_trace(go.Scatter(x=pos, y=mean_b, mode="lines", name=label_b,
        line=dict(color="#E52C91", width=1.9), connectgaps=False))
    return base_layout(fig, title, y_title)

def difference_figure(pos, diff, title, y_title):
    fig = go.Figure()
    fig.add_hline(y=0, line=dict(color="#596579", width=1.5, dash="dash"))
    fig.add_trace(go.Scatter(x=pos, y=diff, mode="lines", name="B − A",
        line=dict(color="#6B4EFF", width=1.9), connectgaps=False))
    return base_layout(fig, title, y_title)

def single_publication_bundle(records):
    """Create per-descriptor and overview figures in PDF/SVG/600-dpi TIFF/PNG."""
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        files = []
        for label, seq in records:
            prof = {d: profile_sequence(seq, d) for d in REGISTRY}
            fig, paths = overview_plot(label, prof, REGISTRY, root / f"{label}_overview")
            plt.close(fig)
            files.extend(paths)
            for d, (pos, val) in prof.items():
                fig, paths = profile_plot(pos, val, REGISTRY[d], label, root / f"{label}_{d}")
                plt.close(fig)
                files.extend(paths)
        out = io.BytesIO()
        with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zf:
            for path in files:
                zf.write(path, path.name)
            zf.writestr("PLOT_NOTES.txt",
                "DNAflexure publication figure exports.\n"
                "PDF and SVG are vector formats; TIFF is 600 dpi with LZW compression.\n"
                "Profiles show raw overlapping k-mer lookup values at k-mer midpoint coordinates.\n"
                "No smoothing, interpolation, rolling average, or cross-descriptor normalization is applied.\n"
                "The axial stretching stiffness unit is reproduced from supplied metadata and requires source verification.\n"
                "NPP and twist-dispersion lookup provenance limitations are described in SCIENTIFIC_DOCUMENTATION.md.\n"
                "Bundled demonstration sequences, if used, are synthetic and not biological observations.\n")
        return out.getvalue()

def comparison_publication_bundle(records_a, records_b, descriptors=None):
    """Create selected descriptor-specific replicate-aware figures and data tables."""
    if not records_a or not records_b:
        raise ValueError("Both comparison groups must contain at least one sequence record.")
    lengths={len(seq) for _,seq in list(records_a)+list(records_b)}
    if len(lengths)!=1:
        raise ValueError("Publication comparison export requires equal-length, positionally aligned sequences.")
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        files = []
        stats_frames = []
        requested=list(descriptors) if descriptors is not None else available_descriptors(REGISTRY)
        available=set(available_descriptors(REGISTRY))
        eligible_descriptors=[d for d in requested if d in available
                              and min(lengths) >= int(REGISTRY[d]["k"])]
        if not eligible_descriptors:
            raise ValueError("No requested descriptor is available for the supplied sequence lengths.")
        for d in eligible_descriptors:
            meta=REGISTRY[d]
            pa = np.asarray([profile_sequence(seq, d)[1] for _, seq in records_a], dtype=float)
            pb = np.asarray([profile_sequence(seq, d)[1] for _, seq in records_b], dtype=float)
            pos = profile_sequence(records_a[0][1], d)[0]
            fig, paths, stat = comparison_plot(pos, pa, pb, meta, root / f"comparison_{d}")
            plt.close(fig)
            files.extend(paths)
            for i, pnt in enumerate(pos):
                stats_frames.append({"descriptor": d, "position_nt": pnt,
                    "mean_A": stat["mean_A"][i], "mean_B": stat["mean_B"][i],
                    "difference_B_minus_A": stat["difference_B_minus_A"][i],
                    "difference_CI95_low": stat["difference_ci_low"][i],
                    "difference_CI95_high": stat["difference_ci_high"][i],
                    "p_value_Welch": stat["p_value_Welch"][i],
                    "q_value_BH": stat["q_value_BH"][i],
                    "n_A": stat["n_A"][i], "n_B": stat["n_B"][i]})
        table = pd.DataFrame(stats_frames)
        # Export aligned nucleotide-frequency logos alongside mechanical descriptor figures.
        # These are sequence-composition summaries, not mechanical-property predictions.
        logo_specs = [
            ("sequence_logo_group_A", [s for _, s in records_a], None, "Group A nucleotide frequency"),
            ("sequence_logo_group_B", [s for _, s in records_b], None, "Group B nucleotide frequency"),
            ("sequence_logo_frequency_difference_B_minus_A", [], difference_matrix(
                [s for _, s in records_a], [s for _, s in records_b]),
             "Nucleotide frequency difference (B − A)"),
        ]
        for stem, seqs, diff, title in logo_specs:
            fig = logo_figure(seqs, title, difference=diff)
            files.extend(_save_formats(fig, root / stem, dpi=600,
                                       formats=("pdf", "svg", "png", "tif")))
            plt.close(fig)
        table = pd.DataFrame(stats_frames)
        out = io.BytesIO()
        with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zf:
            for path in files:
                zf.write(path, path.name)
            zf.writestr("comparison_statistics.csv", table.to_csv(index=False))
            zf.writestr("PLOT_NOTES.txt",
                "Independent-group comparison: faint lines show individual FASTA records; solid lines show group means.\n"
                "Shaded regions show pointwise 95% t confidence intervals. The lower panel shows B-A with a pointwise Welch CI.\n"
                "Welch tests are performed position-wise and BH-adjusted across positions within each descriptor.\n"
                "Inferential summaries require FASTA records to be independent biological/technical replicates.\n"
                "Adjacent k-mer positions are dependent; position-wise tests do not model spatial dependence.\n"
                "Synthetic teaching FASTA records must not be used for biological inference.\n")
        return out.getvalue()


def plot_multimode_profile(sequence, registry=REGISTRY, descriptors=None, output_stem=None,
                          title="DNAflexure | Three-mode B-DNA deformation profile"):
    """Create three vertically stacked, unit-preserving mode panels on a shared 1-based axis.

    `descriptors` maps mode names to one descriptor key. The default picks one available
    descriptor per mode; explicit selection is recommended for manuscript figures.
    """
    modes = ("Bending", "Twisting", "Stretching")
    if descriptors is None:
        defaults = {"Bending":"dnase1_bendability", "Twisting":"twist_dispersion",
                    "Stretching":"axial_stiffness"}
        descriptors = {m:(defaults[m] if defaults[m] in registry else
                          next((k for k,v in registry.items() if v.get("deformation_mode")==m), None))
                       for m in modes}
    if set(descriptors) != set(modes):
        raise ValueError("Provide exactly one descriptor for each of Bending, Twisting and Stretching.")
    fig, axes = plt.subplots(3, 1, figsize=(10.2, 8.2), sharex=True,
                             gridspec_kw={"hspace":0.16})
    colors = MODE_COLORS
    for ax, mode in zip(axes, modes):
        key = descriptors[mode]
        if key not in registry:
            raise KeyError(f"Unknown descriptor {key!r} for {mode}.")
        meta = registry[key]
        if meta.get("deformation_mode") != mode:
            raise ValueError(f"{key} is assigned to {meta.get('deformation_mode')}, not {mode}.")
        x, y = profile_sequence(sequence, key, registry)
        ax.plot(x, y, color=colors[mode], lw=1.65)
        ax.set_ylabel(f"{meta['display_name']}\n({meta['units']})", fontsize=9)
        ax.grid(axis="y", color="#dfe5ec", lw=.65)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.text(.014,.91,mode.upper(),transform=ax.transAxes,va="top",ha="left",
                fontsize=8.5,fontweight="bold",color=colors[mode],
                bbox=dict(boxstyle="round,pad=.35",facecolor=colors[mode],alpha=.10,
                          edgecolor=colors[mode],linewidth=.7))
    axes[-1].set_xlabel("Nucleotide coordinate (1-based; k-mer midpoint)")
    axes[-1].set_xlim(1, len(sequence))
    axes[-1].xaxis.set_major_locator(MaxNLocator(nbins=10, integer=True))
    fig.suptitle(title, fontsize=14, fontweight="bold", y=.995)
    fig.subplots_adjust(left=.12, right=.98, bottom=.09, top=.94, hspace=.34)
    if output_stem:
        stem=Path(output_stem); stem.parent.mkdir(parents=True,exist_ok=True)
        _save_formats(fig, stem)
    return fig

def plot_stretching_dual_regime(sequence, registry=REGISTRY,
                                stiffness_key="axial_stiffness",
                                stacking_key="stacking_energy_kilchherr",
                                output_stem=None, title="Stretching | low-force elasticity and stacking energetics"):
    """Plot local step stiffness and blunt-end stacking free energy on separate y-axes.

    These are distinct observables/regimes; shared x coordinates do not imply
    dimensional equivalence or a common physical scale.
    """
    for key in (stiffness_key, stacking_key):
        if key not in registry:
            raise KeyError(f"Descriptor {key!r} is not present in the registry.")
        if registry[key].get("deformation_mode") != "Stretching":
            raise ValueError(f"{key} is not assigned to the Stretching mode.")
    x1,y1=profile_sequence(sequence,stiffness_key,registry)
    x2,y2=profile_sequence(sequence,stacking_key,registry)
    fig,ax1=plt.subplots(figsize=(10,4.8),layout="constrained")
    ax2=ax1.twinx()
    l1=ax1.plot(x1,y1,color=MODE_COLORS["Stretching"],lw=2.2,ls="-",label=registry[stiffness_key]["display_name"])
    l2=ax2.plot(x2,y2,color=MODE_COLORS["Twisting"],lw=2.2,ls="--",label=registry[stacking_key]["display_name"])
    ax1.set_xlabel("Nucleotide coordinate (1-based; k-mer midpoint)")
    ax1.set_ylabel(f"Local axial stiffness ({registry[stiffness_key]['units']})",color=MODE_COLORS["Stretching"])
    ax2.set_ylabel(f"Blunt-end stacking free energy ({registry[stacking_key]['units']})",color=MODE_COLORS["Twisting"])
    ax1.tick_params(axis="y",labelcolor=MODE_COLORS["Stretching"]); ax2.tick_params(axis="y",labelcolor=MODE_COLORS["Twisting"])
    ax1.grid(axis="y",color="#e3e8ef",lw=.65)
    ax1.spines["top"].set_visible(False); ax2.spines["top"].set_visible(False)
    ax1.set_xlim(1,len(sequence)); ax1.xaxis.set_major_locator(MaxNLocator(nbins=10,integer=True))
    ax1.set_title(title,fontsize=13,fontweight="bold")
    ax1.legend(l1+l2,[x.get_label() for x in l1+l2],loc="upper center",
               bbox_to_anchor=(.5,-.18),ncol=2,frameon=False,fontsize=9)
    ax1.text(.01,.02,"Separate physical observables; do not compare magnitudes across y-axes.",
             transform=ax1.transAxes,fontsize=8,color="#4b5563")
    if output_stem:
        stem=Path(output_stem); stem.parent.mkdir(parents=True,exist_ok=True)
        _save_formats(fig, stem)
    return fig


def results_publication_bundle(records, descriptor, sequence_table, registry=REGISTRY):
    """Export a descriptor-focused Results bundle with figures and underlying data.

    Profiles retain native units and raw k-mer midpoint coordinates. Sequence-level
    distributions use one mean per FASTA record. Raw k-mer distributions are
    explicitly descriptive because adjacent overlapping k-mers are dependent.
    """
    if not records:
        raise ValueError("No sequence records were supplied for export.")
    if descriptor not in registry:
        raise KeyError(f"Unknown descriptor: {descriptor}")
    meta = registry[descriptor]
    eligible_records=[(name,seq) for name,seq in records if len(seq)>=int(meta["k"])]
    excluded_count=len(records)-len(eligible_records)
    if not eligible_records:
        raise ValueError(f"No sequence is long enough for the {meta['k']}-mer descriptor.")
    profiles = [(name, *profile_sequence(seq, descriptor)) for name, seq in eligible_records]
    lengths = {len(seq) for _, seq in eligible_records}
    equal_length = len(lengths) == 1
    color = PALETTE.get(meta.get("category", ""), "#087E83")
    sub = sequence_table[sequence_table["Descriptor"] == descriptor].copy()

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        files = []

        # Profile panel: individual records plus a descriptive mean ± SD when aligned.
        set_publication_style()
        fig, ax = plt.subplots(figsize=(9.2, 4.8), dpi=150)
        cmap = plt.get_cmap("tab20")
        for i, (name, pos, values) in enumerate(profiles):
            values = np.asarray(values, dtype=float)
            ax.plot(pos, values, linewidth=1.0, alpha=0.48,
                    color=cmap(i % 20), label=name if len(eligible_records) <= 12 else None)
        if equal_length and len(profiles) > 1:
            matrix = np.vstack([np.asarray(v, dtype=float) for _, _, v in profiles])
            n = np.sum(np.isfinite(matrix), axis=0)
            mean = np.divide(np.nansum(matrix, axis=0), n,
                             out=np.full(matrix.shape[1], np.nan), where=n > 0)
            sd = np.nanstd(matrix, axis=0, ddof=1)
            x = np.asarray(profiles[0][1], dtype=float)
            ax.fill_between(x, mean - sd, mean + sd, color=color, alpha=.17,
                            linewidth=0, label="Across-sequence ±1 SD")
            ax.plot(x, mean, color=color, linewidth=2.5, label="Across-sequence mean")
        ax.set_title(f"{meta['display_name']} — sequence profiles", loc="left")
        ax.set_xlabel("Sequence position (nt; k-mer midpoint, 1-based)")
        ax.set_ylabel(_axis_unit(meta))
        if profiles and all(len(pos) for _,pos,_ in profiles):
            ax.set_xlim(min(float(np.nanmin(pos)) for _,pos,_ in profiles),
                        max(float(np.nanmax(pos)) for _,pos,_ in profiles))
        _clean_axes(ax)
        if len(eligible_records) <= 12:
            ax.legend(frameon=False, fontsize=7, ncol=2)
        else:
            ax.text(.99, .98, f"{len(eligible_records)} records; individual traces shown without legend",
                    transform=ax.transAxes, ha="right", va="top", fontsize=7, color=MUTED)
        paths = _save_formats(fig, root / f"{descriptor}_profiles")
        plt.close(fig); files.extend(paths)

        # Sequence-level means: each point is one FASTA record.
        fig, ax = plt.subplots(figsize=(7.2, 3.9), dpi=150)
        means = sub["Mean"].to_numpy(dtype=float) if not sub.empty else np.array([])
        means = means[np.isfinite(means)]
        if len(means):
            q1, median, q3 = np.quantile(means, [.25, .5, .75])
            ax.hlines(1, q1, q3, color=color, linewidth=5, alpha=.28, zorder=1,
                      label="Interquartile range")
            ax.vlines(median, .82, 1.18, color=INK, linewidth=1.8, zorder=2,
                      label="Median")
            rng = np.random.default_rng(20261229)
            jitter = rng.uniform(-.075, .075, size=len(means))
            ax.scatter(means, np.ones(len(means)) + jitter, s=42, color=color,
                       edgecolor="white", linewidth=.65, zorder=3,
                       label="One point per sequence")
            ax.set_ylim(.65, 1.35)
            ax.set_yticks([1]); ax.set_yticklabels(["Sequence-level mean"])
            ax.legend(frameon=False, fontsize=7, loc="upper right")
        else:
            ax.text(.5, .5, "No finite sequence-level means", transform=ax.transAxes,
                    ha="center", va="center", color=MUTED)
        ax.set_title(f"Between-sequence distribution — {meta['display_name']}", loc="left")
        ax.set_xlabel(f"Per-sequence mean ({_axis_unit(meta)})")
        _clean_axes(ax)
        paths = _save_formats(fig, root / f"{descriptor}_sequence_means")
        plt.close(fig); files.extend(paths)

        # Raw k-mer values: a descriptive distribution, deterministic plot thinning only.
        fig, ax = plt.subplots(figsize=(max(7.2, min(13, 0.55 * len(eligible_records) + 4)), 4.5), dpi=150)
        raw_plot_values = []
        labels = []
        for name, _, values in profiles:
            values = np.asarray(values, dtype=float)
            values = values[np.isfinite(values)]
            if len(values) > 5000:
                values = values[np.linspace(0, len(values) - 1, 5000, dtype=int)]
            if len(values):
                raw_plot_values.append(values); labels.append(name)
        if raw_plot_values:
            violin = ax.violinplot(raw_plot_values, showmedians=True, showextrema=False,
                                   widths=.78)
            for body in violin["bodies"]:
                body.set_facecolor(color); body.set_edgecolor(color); body.set_alpha(.22)
            for key in ("cmedians",):
                violin[key].set_color(INK); violin[key].set_linewidth(1.2)
            for i, values in enumerate(raw_plot_values, start=1):
                rng = np.random.default_rng(1000 + i)
                sample = values if len(values) <= 250 else values[np.linspace(0, len(values)-1, 250, dtype=int)]
                ax.scatter(rng.normal(i, .045, len(sample)), sample, s=4,
                           alpha=.22, color=color, rasterized=True)
            ax.set_xticks(range(1, len(labels) + 1))
            ax.set_xticklabels(labels, rotation=35, ha="right")
        ax.set_title(f"Within-sequence k-mer lookup distributions — {meta['display_name']}", loc="left")
        ax.set_ylabel(_axis_unit(meta)); ax.set_xlabel("Sequence record")
        _clean_axes(ax)
        paths = _save_formats(fig, root / f"{descriptor}_kmer_distributions")
        plt.close(fig); files.extend(paths)

        # Long-format underlying profiles preserve missing values and coordinates.
        profile_rows = []
        for name, pos, values in profiles:
            for x, value in zip(pos, values):
                profile_rows.append({"Sequence": name, "Descriptor": descriptor,
                                     "Position_nt_kmer_midpoint": float(x),
                                     "Lookup_value": float(value) if np.isfinite(value) else np.nan})
        pd.DataFrame(profile_rows).to_csv(root / f"{descriptor}_profile_values.csv", index=False)
        files.append(root / f"{descriptor}_profile_values.csv")
        sub.to_csv(root / f"{descriptor}_sequence_statistics.csv", index=False)
        files.append(root / f"{descriptor}_sequence_statistics.csv")
        (root / "EXPORT_NOTES.txt").write_text(
            "DNAflexure descriptor Results export\n"
            f"Descriptor: {meta['display_name']} ({descriptor})\n"
            f"Mode: {meta.get('deformation_mode', meta.get('category', 'Unassigned'))}\n"
            f"Units: {meta.get('units', 'unspecified')}\n"
            f"Records analysed: {len(eligible_records)}\n"
            f"Records excluded as shorter than k: {excluded_count}\n"
            f"Equal sequence lengths among analysed records: {equal_length}\n"
            "Profile coordinates are 1-based k-mer midpoint positions. No smoothing or cross-descriptor normalization is applied.\n"
            "The sequence-level distribution contains one mean per FASTA record.\n"
            "The k-mer distribution is descriptive only: adjacent overlapping k-mers are spatially dependent.\n"
            "Plot-only thinning is deterministic; CSV profile values retain every returned k-mer value.\n"
            f"Source: {meta.get('source_citation', meta.get('source', 'Not specified'))}\n"
            f"DOI: {meta.get('doi') or 'Not supplied'}\n"
            f"Provenance status: {meta.get('status', 'unverified')}\n",
            encoding="utf-8")
        files.append(root / "EXPORT_NOTES.txt")
        out = io.BytesIO()
        with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zf:
            for path in files:
                zf.write(path, path.name)
        return out.getvalue()


def comparative_profile_matrix(records, descriptors=None, registry=REGISTRY):
    """Return sequence-level native means and descriptor-wise z scores.

    Native means are retained unchanged. Z scores are a separate, explicitly
    derived matrix used only to compare relative patterns across descriptors.
    Missing sequence/descriptor combinations remain NaN.
    """
    from dnaflex_analysis import sequence_level_table
    descriptors = list(descriptors or available_descriptors(registry))
    # Disambiguate repeated FASTA headers while preserving their original labels.
    counts = {}
    unique_records = []
    for name, seq in records:
        counts[name] = counts.get(name, 0) + 1
        label = name if counts[name] == 1 else f"{name}__record_{counts[name]}"
        unique_records.append((label, seq))
    table = sequence_level_table(unique_records, descriptors)
    if table.empty:
        raise ValueError("No sequence-level descriptor values are available.")
    native = table.pivot(index="Sequence", columns="Descriptor", values="Mean")
    # Pivot tables sort columns; restore the user-selected descriptor order.
    order = [name for name, _ in unique_records if name in native.index]
    native = native.reindex(index=order, columns=[d for d in descriptors if d in native.columns])
    z = native.copy().astype(float)
    for col in z.columns:
        values = z[col].to_numpy(dtype=float)
        finite = np.isfinite(values)
        if finite.sum() < 2:
            z[col] = np.nan
            continue
        mean = float(np.mean(values[finite]))
        sd = float(np.std(values[finite], ddof=1))
        z[col] = (z[col] - mean) / sd if sd > 0 else np.nan
    return native, z, table


def comparative_heatmap_figure(native, zscores, descriptors, registry=REGISTRY, mode=None):
    """Heatmap of per-sequence means; cells are column-wise z scores.

    Descriptor-specific native-scale values are provided separately in CSV.
    Each column is standardized independently to prevent unit/scale dominance.
    """
    set_publication_style()
    descriptors = [d for d in descriptors if d in zscores.columns and
                   (mode is None or registry[d].get("deformation_mode") == mode)]
    if not descriptors:
        raise ValueError("No descriptors are available for this heatmap.")
    matrix = zscores.loc[:, descriptors]
    fig, ax = plt.subplots(figsize=(max(7.5, .95 * len(descriptors) + 3),
                                    max(3.8, .34 * len(matrix) + 2)), dpi=150)
    masked = np.ma.masked_invalid(matrix.to_numpy(dtype=float))
    image = ax.imshow(masked, aspect="auto", interpolation="nearest", cmap="RdBu_r",
                      vmin=-2.5, vmax=2.5)
    ax.set_yticks(np.arange(len(matrix)))
    ax.set_yticklabels(matrix.index.tolist())
    ax.set_xticks(np.arange(len(descriptors)))
    ax.set_xticklabels([registry[d].get("display_name", d) for d in descriptors], rotation=40, ha="right")
    ax.set_title(f"{mode or 'Selected descriptors'} — sequence-level profile heatmap", loc="left")
    ax.set_xlabel("Descriptor (each column standardized across sequences)")
    ax.set_ylabel("Sequence record")
    cb = fig.colorbar(image, ax=ax, fraction=.025, pad=.025)
    cb.set_label("Descriptor-wise z score")
    ax.set_facecolor("#eeeeee")
    fig.tight_layout()
    return fig


def comparative_cluster_figure(zscores, registry=REGISTRY):
    """Hierarchical clustering of complete cases using Euclidean distance/average linkage."""
    from scipy.cluster.hierarchy import linkage, dendrogram
    from scipy.spatial.distance import pdist
    complete = zscores.dropna(axis=0, how="any").dropna(axis=1, how="any")
    variable = [c for c in complete.columns if np.nanstd(complete[c].to_numpy(dtype=float), ddof=1) > 0]
    complete = complete.loc[:, variable]
    if len(complete) < 3:
        raise ValueError("Hierarchical clustering requires at least three complete sequence records.")
    if complete.shape[1] < 2:
        raise ValueError("Hierarchical clustering requires at least two variable descriptors.")
    distances = pdist(complete.to_numpy(dtype=float), metric="euclidean")
    if not np.all(np.isfinite(distances)):
        raise ValueError("Non-finite distances remain after complete-case filtering.")
    tree = linkage(distances, method="average")
    set_publication_style()
    fig, ax = plt.subplots(figsize=(max(7.5, .55 * len(complete) + 3), 4.8), dpi=150)
    dendrogram(tree, labels=complete.index.tolist(), leaf_rotation=45, leaf_font_size=8,
               color_threshold=0, above_threshold_color="#087E83", ax=ax)
    ax.set_title("Hierarchical clustering of sequence-level descriptor profiles", loc="left")
    ax.set_ylabel("Euclidean distance (descriptor-wise z scores)")
    ax.set_xlabel(f"Sequence record ({len(complete)} complete cases; average linkage)")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(INK); ax.spines["bottom"].set_color(INK)
    ax.tick_params(axis="both", colors=INK, length=3)
    ax.grid(axis="y", color=GRID, linewidth=.55, alpha=.8)
    ax.set_axisbelow(True)
    fig.tight_layout()
    return fig, complete, tree


def comparative_pca_figure(zscores, registry=REGISTRY):
    """PCA of complete-case, descriptor-wise standardized sequence means."""
    from scipy.linalg import svd
    complete = zscores.dropna(axis=0, how="any").dropna(axis=1, how="any")
    variable = [c for c in complete.columns if np.nanstd(complete[c].to_numpy(dtype=float), ddof=1) > 0]
    complete = complete.loc[:, variable]
    if len(complete) < 3:
        raise ValueError("PCA requires at least three complete sequence records.")
    if complete.shape[1] < 2:
        raise ValueError("PCA requires at least two variable descriptors.")
    x = complete.to_numpy(dtype=float)
    x = x - x.mean(axis=0, keepdims=True)
    u, singular, vt = svd(x, full_matrices=False)
    scores = u * singular
    variance = singular ** 2
    ratios = variance / variance.sum() if variance.sum() else np.zeros_like(variance)
    fig, ax = plt.subplots(figsize=(7.2, 5.5), dpi=150)
    ax.scatter(scores[:, 0], scores[:, 1], s=58, color="#087E83", edgecolor="white", linewidth=.8)
    for i, label in enumerate(complete.index):
        ax.annotate(str(label), (scores[i, 0], scores[i, 1]), xytext=(5, 4),
                    textcoords="offset points", fontsize=8, color=INK)
    ax.axhline(0, color=GRID, linewidth=.8); ax.axvline(0, color=GRID, linewidth=.8)
    ax.set_xlabel(f"PC1 ({ratios[0]*100:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({ratios[1]*100:.1f}% variance)")
    ax.set_title("PCA of sequence-level descriptor profiles", loc="left")
    _clean_axes(ax); fig.tight_layout()
    loadings = pd.DataFrame(vt[:2].T, index=complete.columns, columns=["PC1_loading", "PC2_loading"])
    return fig, complete, scores, ratios, loadings


def comparative_overview_figure(native, zscores, registry=REGISTRY):
    """Coordinated three-panel view; each descriptor column is independently z-scored."""
    import textwrap
    set_publication_style()
    modes = ("Bending", "Twisting", "Stretching")
    fig, axes = plt.subplots(1, 3, figsize=(17, max(4.2, .34 * len(zscores) + 2)),
                             dpi=150, sharey=True, gridspec_kw={"wspace": .32})
    im = None
    for ax, mode in zip(axes, modes):
        desc = [d for d in zscores.columns if registry[d].get("deformation_mode") == mode]
        if not desc:
            ax.text(.5, .5, "No descriptors", ha="center", va="center", transform=ax.transAxes)
            ax.set_title(mode); continue
        mat = np.ma.masked_invalid(zscores[desc].to_numpy(dtype=float))
        im = ax.imshow(mat, aspect="auto", interpolation="nearest", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
        ax.set_title(mode, color=PALETTE[mode], fontweight="bold")
        ax.set_xticks(range(len(desc)))
        ax.set_xticklabels([textwrap.fill(str(registry[d].get("display_name", d)), width=19)
                            for d in desc], rotation=32, ha="right", fontsize=7)
        ax.set_xlabel("Descriptor-wise z score")
        ax.set_yticks(range(len(zscores)))
        ax.set_yticklabels(zscores.index.tolist(), fontsize=8)
    fig.suptitle("Coordinated sequence-level mechanical descriptor overview", x=.02, ha="left", fontsize=14, fontweight="bold")
    if im is not None:
        fig.colorbar(im, ax=axes.tolist(), fraction=.018, pad=.02, label="Descriptor-wise z score")
    fig.subplots_adjust(left=.08, right=.91 if im is not None else .98, bottom=.34, top=.84, wspace=.32)
    return fig


def comparative_publication_bundle(records, descriptors=None, registry=REGISTRY):
    """Build a reproducible comparative analysis bundle with figures and data tables."""
    if len(records) < 2:
        raise ValueError("Comparative analysis requires at least two sequence records.")
    descriptors = [d for d in (descriptors or available_descriptors(registry)) if d in registry]
    if not descriptors:
        raise ValueError("Select at least one available descriptor.")
    native, zscores, table = comparative_profile_matrix(records, descriptors, registry)
    with tempfile.TemporaryDirectory() as td:
        root = Path(td); files = []
        for mode in ("Bending", "Twisting", "Stretching"):
            mode_desc = [d for d in descriptors if registry[d].get("deformation_mode") == mode]
            if mode_desc:
                fig = comparative_heatmap_figure(native, zscores, mode_desc, registry, mode)
                paths = _save_formats(fig, root / f"{mode.lower()}_descriptor_heatmap")
                plt.close(fig); files.extend(paths)
        fig = comparative_overview_figure(native, zscores, registry)
        paths = _save_formats(fig, root / "three_mode_overview")
        plt.close(fig); files.extend(paths)
        analysis_notes = []
        try:
            fig, clustered, tree = comparative_cluster_figure(zscores, registry)
            paths = _save_formats(fig, root / "hierarchical_clustering")
            plt.close(fig); files.extend(paths)
            clustered.to_csv(root / "clustering_complete_case_matrix_zscores.csv")
            files.append(root / "clustering_complete_case_matrix_zscores.csv")
            analysis_notes.append(f"Clustering: {len(clustered)} complete cases; {clustered.shape[1]} variable descriptors; Euclidean distance; average linkage.")
        except ValueError as exc:
            analysis_notes.append(f"Clustering not generated: {exc}")
        try:
            fig, complete, scores, ratios, loadings = comparative_pca_figure(zscores, registry)
            paths = _save_formats(fig, root / "pca_sequence_profiles")
            plt.close(fig); files.extend(paths)
            score_table = pd.DataFrame(scores[:, :2], index=complete.index, columns=["PC1_score", "PC2_score"])
            score_table.to_csv(root / "pca_scores.csv")
            loadings.to_csv(root / "pca_loadings.csv")
            files.extend([root / "pca_scores.csv", root / "pca_loadings.csv"])
            analysis_notes.append(f"PCA: {len(complete)} complete cases; {complete.shape[1]} variable descriptors; PC1={ratios[0]*100:.3f}%; PC2={ratios[1]*100:.3f}% variance.")
        except ValueError as exc:
            analysis_notes.append(f"PCA not generated: {exc}")
        native.to_csv(root / "sequence_descriptor_native_means.csv")
        zscores.to_csv(root / "sequence_descriptor_zscores.csv")
        table.to_csv(root / "sequence_level_statistics_long.csv", index=False)
        files.extend([root / "sequence_descriptor_native_means.csv", root / "sequence_descriptor_zscores.csv", root / "sequence_level_statistics_long.csv"])
        (root / "COMPARATIVE_ANALYSIS_NOTES.txt").write_text(
            "DNAflexure comparative sequence analysis\n\n"
            "Native descriptor means are retained in sequence_descriptor_native_means.csv.\n"
            "Heatmaps, clustering and PCA use descriptor-wise z scores across the submitted sequence set.\n"
            "Z scores are relative to this submitted set and are not physical values or a composite flexibility score.\n"
            "Clustering and PCA use complete cases only; no missing-value imputation is performed.\n"
            "Clustering uses Euclidean distance and average linkage. PCA uses centered SVD on the z-score matrix.\n"
            "Each sequence record is one observational row; records are not automatically biological replicates.\n\n"
            + "\n".join(analysis_notes) + "\n", encoding="utf-8")
        files.append(root / "COMPARATIVE_ANALYSIS_NOTES.txt")
        output = io.BytesIO()
        with zipfile.ZipFile(output, "w", zipfile.ZIP_DEFLATED) as archive:
            for path in files:
                archive.write(path, path.name)
        return output.getvalue()
