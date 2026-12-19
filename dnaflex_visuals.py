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
from dnaflex_analysis import REGISTRY, profile_sequence

plt.rcParams["font.family"] = "sans-serif"

plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]

BASE_COLORS = {"A":"#168A45", "C":"#2864B4", "G":"#D69A16", "T":"#C43D4B"}

BASES = "ACGT"

def frequency_matrix(sequences):
    if not sequences:
        raise ValueError("No sequences supplied for logo.")
    lengths={len(s) for s in sequences}
    if len(lengths)!=1:
        raise ValueError("Sequence logos require equal-length aligned sequences.")
    L=lengths.pop()
    rows=[]
    for i in range(L):
        valid=[s[i] for s in sequences if s[i] in BASES]
        n=len(valid)
        rows.append({b:(valid.count(b)/n if n else 0.0) for b in BASES})
    return pd.DataFrame(rows,columns=list(BASES))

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

INK = "#172033"

MUTED = "#526174"

GRID = "#D9E1EA"

PALETTE = {
    "bending": "#1677B8",
    "bending_associated": "#1677B8",
    "torsional": "#7B2CBF",
    "axial_stretching": "#D63384",
    "intrinsic_curvature": "#238636",
}

DATASET_A = "#2166AC"

DATASET_B = "#B2182B"

DIFF = "#5E3C99"

def set_publication_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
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

def _save_formats(fig, stem: Path, dpi=600):
    stem.parent.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in ("pdf", "svg", "tif", "png"):
        path = stem.with_suffix("." + ext)
        kwargs = {"bbox_inches": "tight", "facecolor": "white"}
        if ext in ("tif", "png"):
            kwargs["dpi"] = dpi
        if ext == "tif":
            kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(path, **kwargs)
        paths.append(path)
    return paths

def _axis_unit(meta):
    name = meta.get("display_name", "")
    if name.startswith("DNase") or name.startswith("Nucleosome"):
        return "Arbitrary units (a.u.)"
    if name.startswith("Twist"):
        return "Degrees (°; as supplied)"
    if name.startswith("Axial"):
        return "pN Å⁻¹*"
    if name.startswith("Wedge"):
        return "Degrees (°)"
    return meta.get("units", "Lookup value")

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

def _mean_ci(x, confidence=0.95):
    x = np.asarray(x, dtype=float)
    n = np.sum(np.isfinite(x), axis=0)
    mean = np.full(x.shape[1], np.nan)
    lo = np.full(x.shape[1], np.nan)
    hi = np.full(x.shape[1], np.nan)
    for j in range(x.shape[1]):
        vals = x[:, j]
        vals = vals[np.isfinite(vals)]
        if vals.size == 0:
            continue
        mean[j] = vals.mean()
        if vals.size >= 2:
            sem = stats.sem(vals)
            crit = stats.t.ppf((1 + confidence) / 2, vals.size - 1)
            lo[j], hi[j] = mean[j] - crit * sem, mean[j] + crit * sem
    return mean, lo, hi, n

def _welch_difference_ci(a, b, confidence=0.95):
    """CI for mean(B)-mean(A), Welch-Satterthwaite; independent groups."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    d = np.full(a.shape[1], np.nan)
    lo = np.full_like(d, np.nan)
    hi = np.full_like(d, np.nan)
    p = np.full_like(d, np.nan)
    for j in range(a.shape[1]):
        av = a[:, j]; av = av[np.isfinite(av)]
        bv = b[:, j]; bv = bv[np.isfinite(bv)]
        if len(av) < 2 or len(bv) < 2:
            continue
        va, vb = np.var(av, ddof=1), np.var(bv, ddof=1)
        se2 = va/len(av) + vb/len(bv)
        if se2 <= 0:
            d[j] = bv.mean() - av.mean()
            # The sampling variance is not estimable from constant groups;
            # retain the descriptive difference but do not fabricate inference.
            continue
        df_num = se2**2
        df_den = (va/len(av))**2/(len(av)-1) + (vb/len(bv))**2/(len(bv)-1)
        df = df_num/df_den if df_den > 0 else np.inf
        se = np.sqrt(se2)
        crit = stats.t.ppf((1+confidence)/2, df)
        d[j] = bv.mean() - av.mean()
        lo[j], hi[j] = d[j] - crit*se, d[j] + crit*se
        p[j] = stats.ttest_ind(av, bv, equal_var=False).pvalue
    return d, lo, hi, p

def _bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return q
    ix = np.where(ok)[0]
    order = np.argsort(p[ok])
    ranked = p[ok][order]
    adj = ranked * len(ranked) / np.arange(1, len(ranked)+1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    q[ix[order]] = np.clip(adj, 0, 1)
    return q

def comparison_plot(positions, profiles_a, profiles_b, meta, output_stem=None,
                    label_a="Dataset A", label_b="Dataset B"):
    """Replicate-aware means/95% CIs plus an independent-group B-A effect panel."""
    set_publication_style()
    a = np.asarray(profiles_a, dtype=float)
    b = np.asarray(profiles_b, dtype=float)
    if a.ndim != 2 or b.ndim != 2 or a.shape[1] != b.shape[1]:
        raise ValueError("Replicate profiles must be 2D arrays with equal positional lengths.")
    x = np.asarray(positions, dtype=float)
    ma, la, ha, na = _mean_ci(a)
    mb, lb, hb, nb = _mean_ci(b)
    diff, dl, dh, p = _welch_difference_ci(a, b)
    q = _bh(p)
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

COLORS = {"bending": "#1685D8", "bending_associated": "#1685D8", "torsional": "#8527B8",
          "axial_stretching": "#E52C91", "intrinsic_curvature": "#24965A"}

INK = "#172033"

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

def bh_adjust(p_values):
    p = np.asarray(p_values, dtype=float)
    q = np.full(p.shape, np.nan)
    good = np.isfinite(p)
    if not good.any():
        return q
    pv = p[good]
    order = np.argsort(pv)
    ranked = pv[order]
    m = len(ranked)
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    restored = np.empty(m)
    restored[order] = np.clip(adj, 0, 1)
    q[good] = restored
    return q

def compare_replicates(profiles_a, profiles_b):
    """Position-wise summary and Welch tests; records are treated as independent replicates."""
    a = np.asarray(profiles_a, dtype=float)
    b = np.asarray(profiles_b, dtype=float)
    if a.ndim != 2 or b.ndim != 2 or a.shape[1] != b.shape[1]:
        raise ValueError("All records in both datasets must have equal profile lengths for positional comparison.")
    ma, mb = np.nanmean(a, axis=0), np.nanmean(b, axis=0)
    def ci(x):
        n = np.sum(np.isfinite(x), axis=0)
        mean = np.nanmean(x, axis=0)
        sem = stats.sem(x, axis=0, nan_policy="omit") if x.shape[0] > 1 else np.full(x.shape[1], np.nan)
        df = np.maximum(n - 1, 1)
        tcrit = stats.t.ppf(0.975, df)
        return mean - tcrit * sem, mean + tcrit * sem
    cia = ci(a) if a.shape[0] >= 2 else None
    cib = ci(b) if b.shape[0] >= 2 else None
    if a.shape[0] >= 2 and b.shape[0] >= 2:
        p = np.array([stats.ttest_ind(a[:, i], b[:, i], equal_var=False, nan_policy="omit").pvalue
                      if np.isfinite(a[:, i]).sum() >= 2 and np.isfinite(b[:, i]).sum() >= 2 else np.nan
                      for i in range(a.shape[1])])
        q = bh_adjust(p)
    else:
        p = q = np.full(a.shape[1], np.nan)
    return ma, mb, cia, cib, p, q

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

def comparison_publication_bundle(records_a, records_b):
    """Create descriptor-specific replicate-aware comparison figures and data tables."""
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        files = []
        stats_frames = []
        for d, meta in REGISTRY.items():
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
            for ext in ("pdf", "svg", "png", "tif"):
                path = root / f"{stem}.{ext}"
                kwargs = {"bbox_inches": "tight", "facecolor": "white"}
                if ext in ("png", "tif"):
                    kwargs["dpi"] = 600
                if ext == "tif":
                    kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
                fig.savefig(path, **kwargs)
                files.append(path)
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
    colors = {"Bending":"#2166ac","Twisting":"#1b9e91","Stretching":"#d95f5f"}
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
        ax.text(.012,.90,mode,transform=ax.transAxes,va="top",ha="left",
                fontsize=10,fontweight="bold",color=colors[mode])
    axes[-1].set_xlabel("Nucleotide coordinate (1-based; k-mer midpoint)")
    axes[-1].set_xlim(1, len(sequence))
    axes[-1].xaxis.set_major_locator(MaxNLocator(nbins=10, integer=True))
    fig.suptitle(title, fontsize=14, fontweight="bold", y=.995)
    fig.tight_layout(rect=[0,0,1,.98])
    if output_stem:
        stem=Path(output_stem); stem.parent.mkdir(parents=True,exist_ok=True)
        for ext in ("png","tif","pdf","svg"):
            fig.savefig(stem.with_suffix("."+ext), dpi=600 if ext in ("png","tif") else None,
                        bbox_inches="tight")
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
    l1=ax1.plot(x1,y1,color="#2166ac",lw=1.8,label=registry[stiffness_key]["display_name"])
    l2=ax2.plot(x2,y2,color="#d95f5f",lw=1.8,label=registry[stacking_key]["display_name"])
    ax1.set_xlabel("Nucleotide coordinate (1-based; k-mer midpoint)")
    ax1.set_ylabel(f"Local axial stiffness ({registry[stiffness_key]['units']})",color="#2166ac")
    ax2.set_ylabel(f"Blunt-end stacking free energy ({registry[stacking_key]['units']})",color="#d95f5f")
    ax1.tick_params(axis="y",labelcolor="#2166ac"); ax2.tick_params(axis="y",labelcolor="#d95f5f")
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
        for ext in ("png","tif","pdf","svg"):
            fig.savefig(stem.with_suffix("."+ext),dpi=600 if ext in ("png","tif") else None,
                        bbox_inches="tight")
    return fig
