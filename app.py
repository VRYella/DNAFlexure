from __future__ import annotations
import io, re, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
import matplotlib.pyplot as plt
from scipy import stats
from dnaflex_visuals import (logo_figure, difference_matrix, comparison_publication_bundle,
    plot_multimode_profile, plot_stretching_dual_regime)
from dnaflex_analysis import (REGISTRY, MODE_DESCRIPTORS, DEFORMATION_MODES, parse_sequences, profile_sequence, sequence_level_table,
    group_summary_tests, positional_two_group, sliding_window_profiles, bh_adjust)
from ui_config import (APP_CSS, APP_TITLE, APP_ICON, APP_LAYOUT, APP_INITIAL_SIDEBAR,
    PLOT_HEIGHT, PLOT_LINE_WIDTH, DEFAULT_WINDOW_NT, DEFAULT_STEP_NT,
    SHOW_INDIVIDUAL_WINDOW_TRACES, MAX_UPLOAD_MB, COLOR_A, COLOR_B, COLOR_DIFFERENCE, CACHE_MAX_ENTRIES)

st.set_page_config(page_title=APP_TITLE, page_icon=APP_ICON, layout=APP_LAYOUT, initial_sidebar_state=APP_INITIAL_SIDEBAR)

# NonBDNAFinder-inspired visual language: dark framed tabs, saturated page gradients,
# page-coloured section headers, compact scientific cards and a warm upload surface.
st.markdown(APP_CSS,unsafe_allow_html=True)
st.markdown("<div class='hero'><span class='brand'>DNAflexure</span><span class='tag'>Computational platform for analysis of sequence-encoded mechanical flexibility of B-DNA</span></div>",unsafe_allow_html=True)

def page_head(label,kind):
    st.markdown(f"<div class='page-head head-{kind}'>{label}</div>",unsafe_allow_html=True)

def card_title(s):
    st.markdown(f"<div class='section-title'>{s}</div>",unsafe_allow_html=True)

def parse_upload(upload):
    if upload is None: return []
    return parse_sequences(upload.getvalue().decode("utf-8",errors="replace"))

def ncbi_fetch(query,mode,email):
    q=query.strip()
    if not q: raise ValueError("Enter an NCBI identifier or interval.")
    base="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
    params={"tool":"DNAflexure","email":email.strip() or "anonymous@example.org"}
    if mode=="Genome interval":
        m=re.fullmatch(r"([^:]+):(\d+)-(\d+)",q)
        if not m: raise ValueError("Use ACCESSION:START-END, for example NC_000913.3:1000-5000.")
        acc,start,end=m.group(1),int(m.group(2)),int(m.group(3))
        if start<1 or end<start: raise ValueError("Coordinates must be 1-based inclusive and START ≤ END.")
        r=requests.get(base+"/efetch.fcgi",params={**params,"db":"nuccore","id":acc,"seq_start":start,"seq_stop":end,"rettype":"fasta","retmode":"text"},timeout=60)
    elif mode=="Gene ID":
        r0=requests.get(base+"/esearch.fcgi",params={**params,"db":"gene","term":f"{q}[GeneID]","retmode":"json"},timeout=30); r0.raise_for_status()
        ids=r0.json().get("esearchresult",{}).get("idlist",[])
        if not ids: raise ValueError("NCBI Gene ID was not found.")
        r1=requests.get(base+"/elink.fcgi",params={**params,"dbfrom":"gene","db":"nuccore","id":ids[0],"retmode":"json"},timeout=30); r1.raise_for_status()
        links=[v for item in r1.json().get("linksets",[]) for db in item.get("linksetdbs",[]) for v in db.get("links",[])]
        if not links: raise ValueError("No nucleotide record linked to this Gene ID.")
        r=requests.get(base+"/efetch.fcgi",params={**params,"db":"nuccore","id":links[0],"rettype":"fasta","retmode":"text"},timeout=60)
    else:
        r=requests.get(base+"/efetch.fcgi",params={**params,"db":"nuccore","id":q,"rettype":"fasta","retmode":"text"},timeout=60)
    r.raise_for_status()
    if not r.text.lstrip().startswith(">"): raise ValueError("NCBI did not return a FASTA record.")
    return parse_sequences(r.text)

def fig_bytes(fig,fmt="png",dpi=600):
    b=io.BytesIO(); fig.savefig(b,format=fmt,dpi=dpi,bbox_inches="tight"); return b.getvalue()


@st.cache_data(max_entries=CACHE_MAX_ENTRIES, show_spinner=False)
def cached_profile_sequence(sequence, descriptor):
    """Cache deterministic sequence/descriptor profiles across Streamlit reruns."""
    return profile_sequence(sequence, descriptor)

@st.cache_data(max_entries=CACHE_MAX_ENTRIES, show_spinner=False)
def cached_window_profiles(records, descriptor, window_nt, step_nt):
    """Cache deterministic sliding-window calculations for repeated UI reruns."""
    return sliding_window_profiles(records, descriptor, window_nt, step_nt)

PLOT_COLORS = {"A":COLOR_A,"B":COLOR_B,"difference":COLOR_DIFFERENCE,
               "bending":"#1677B8","torsional":"#7B2CBF",
               "stretching":"#D63384","curvature":"#238636"}

def polish_figure(fig, height=PLOT_HEIGHT):
    """Apply consistent Arial typography, publication-weight traces and clean axes."""
    fig.update_layout(
        template="plotly_white", height=height,
        font=dict(family='Inter, ui-sans-serif, system-ui, -apple-system, BlinkMacSystemFont, Segoe UI, sans-serif', size=14, color="#172033"),
        title=dict(font=dict(family='Inter, ui-sans-serif, system-ui, -apple-system, BlinkMacSystemFont, Segoe UI, sans-serif', size=19, color="#172033"),
                   x=0.015, xanchor="left"),
        paper_bgcolor="white", plot_bgcolor="white",
        margin=dict(l=78, r=28, t=78, b=68),
        hovermode="x unified",
        legend=dict(font=dict(family='Inter, ui-sans-serif, system-ui, sans-serif', size=12),
                    bgcolor="rgba(255,255,255,.88)", bordercolor="#D8E0EA",
                    borderwidth=1, orientation="h", y=1.12, x=0),
    )
    fig.update_xaxes(
        title_font=dict(family='Inter, ui-sans-serif, system-ui, sans-serif', size=15),
        tickfont=dict(family='Inter, ui-sans-serif, system-ui, sans-serif', size=12),
        showline=True, linewidth=1.5, linecolor="#344256",
        ticks="outside", tickwidth=1.2, ticklen=5,
        showgrid=False, zeroline=False,
    )
    fig.update_yaxes(
        title_font=dict(family='Inter, ui-sans-serif, system-ui, sans-serif', size=15),
        tickfont=dict(family='Inter, ui-sans-serif, system-ui, sans-serif', size=12),
        showline=True, linewidth=1.5, linecolor="#344256",
        ticks="outside", tickwidth=1.2, ticklen=5,
        showgrid=True, gridcolor="#E7ECF2", gridwidth=0.8,
        zeroline=False,
    )
    for trace in fig.data:
        if getattr(trace, "mode", None) and "lines" in trace.mode:
            current = trace.line.width if trace.line and trace.line.width else 1.5
            trace.line.width = max(float(current), PLOT_LINE_WIDTH)
        if getattr(trace, "type", "") in ("box", "violin"):
            trace.line.width = max(float(trace.line.width or 1), 1.8)
    return fig

def show_plot(fig, height=PLOT_HEIGHT, key=None):
    polish_figure(fig, height=height)
    st.plotly_chart(fig, use_container_width=True, key=key,
                    config={"displaylogo":False, "responsive":True,
                            "toImageButtonOptions":{"format":"svg","filename":"DNAflexure_plot"}})

def read_example(name):
    """Load an optional bundled example without making the app depend on it.

    The source repository may be deployed with a different working directory or
    with only part of the example-data folder committed. Missing literature
    examples return an empty string; they are never silently replaced by
    synthetic sequences.
    """
    app_dir = Path(__file__).resolve().parent
    candidates = (
        app_dir / "datasets" / name,
        app_dir / "datasets" / "examples" / name,
        app_dir / "data" / "datasets" / name,
        app_dir.parent / "datasets" / name,
        Path.cwd() / "datasets" / name,
    )
    for path in candidates:
        try:
            if path.is_file():
                return path.read_text(encoding="utf-8")
        except OSError:
            continue

    # Small, explicitly synthetic examples keep the basic input tutorial usable.
    seed = "ATGCGTACGATCGGCTAACGTAGCTAGGCTAACGTTAGCGATCGATGCTAGCTAGGCTA"
    fallback = {
        "single_sequence_example.fasta": f">synthetic_single_sequence\\n{seed}\\n",
        "single_sequence_plain.txt": seed + "\\n",
        "multi_sequence_aligned.fasta": (
            f">synthetic_rep_1\\n{seed}\\n>synthetic_rep_2\\n{seed[:18]}A{seed[19:]}\\n"
        ),
        "wrapped_sequence_plain.txt": seed[:30] + "\\n" + seed[30:] + "\\n",
        "two_group_combined.fasta": (
            f">GroupA_rep1\\n{seed}\\n>GroupA_rep2\\n{seed[:18]}A{seed[19:]}\\n"
            f">GroupB_rep1\\n{seed[:18]}T{seed[19:]}\\n>GroupB_rep2\\n{seed[:18]}C{seed[19:]}\\n"
        ),
        "long_sequence_example.fasta": f">synthetic_long_sequence\\n{seed * 180}\\n",
        "ambiguous_sequence_qc.fasta": f">synthetic_with_ambiguous_bases\\n{seed[:20]}NNNN{seed[24:]}\\n",
    }
    return fallback.get(name, "")

if "records" not in st.session_state: st.session_state.records=[]
if "two_a" not in st.session_state: st.session_state.two_a=[]
if "two_b" not in st.session_state: st.session_state.two_b=[]

tabs=st.tabs(["🏠 Home","📥 Upload & Analyse","📊 Results","⚙️ Advanced","📚 Documentation"])

# HOME
with tabs[0]:
    page_head("Three-mode framework for B-DNA mechanical flexibility","home")
    app_dir = Path(__file__).resolve().parent
    image_candidates = (
        app_dir / "flexibility_modes.webp",
        app_dir / "flexibility_modes.png",
        app_dir.parent / "flexibility_modes.webp",
    )
    home_image = next((p for p in image_candidates if p.is_file()), None)
    if home_image is not None:
        st.image(str(home_image), use_container_width=True)
        st.caption("Conceptual illustration of bending, torsional and axial-stretching flexibility. The three modes are analysed as distinct physical observables.")
    else:
        st.warning("The Home illustration is missing. Restore flexibility_modes.webp to the application directory.")

    mode_cols = st.columns(3, gap="medium")
    mode_cards = [
        ("Bending", "Curvature response", "Sequence-dependent bendability, wedge-angle descriptors and persistence length.", "#1769AA"),
        ("Twisting", "Torsional response", "Mean helical twist and local twist variability; geometry is distinguished from torsional stiffness.", "#7628A6"),
        ("Stretching", "Axial response", "Local axial stiffness, helical rise and stacking free energy are retained on their own scales.", "#C02672"),
    ]
    for col, (name, subtitle, detail, accent) in zip(mode_cols, mode_cards):
        with col:
            st.markdown(
                f"<div class='section-card mode-card' style='border-top:4px solid {accent}'>"
                f"<div class='section-title'>{name}</div><div class='small-muted'>{subtitle}</div>"
                f"<p>{detail}</p></div>", unsafe_allow_html=True
            )

    st.markdown(
        "<div class='section-card'><div class='section-title'>Analysis principle</div>"
        "<p>DNAflexure maps overlapping sequence k-mers to descriptor-specific values. Each descriptor remains on its native physical or empirical scale; "
        "bending, twisting and stretching measurements are not collapsed into a composite flexibility score. Proxy descriptors are interpreted within "
        "their stated provenance and limitations.</p></div>", unsafe_allow_html=True
    )
    card_title("Supported analyses")
    c = st.columns(4, gap="medium")
    for col, title, desc in zip(
        c,
        ["Single sequence", "Multi-FASTA", "Two-group comparison", "Sliding-window analysis"],
        ["Position-resolved descriptor profiles.", "Sequence overlays and distribution summaries.", "Effect sizes, confidence intervals and corrected tests when replicate assumptions are met.", "Window-averaged profiles for long sequences."],
    ):
        with col:
            st.markdown(
                f"<div class='section-card'><b>{title}</b><p class='small-muted'>{desc}</p></div>",
                unsafe_allow_html=True,
            )
    st.caption("See Documentation for descriptor provenance, units, statistical assumptions and interpretation limits.")

# UPLOAD
with tabs[1]:
    page_head("Sequence upload and input preparation","upload")
    st.markdown(f"<div class='section-card'><div class='section-title'>Select an input method</div>Upload FASTA, paste FASTA or plain DNA, load examples, or retrieve a sequence from NCBI. Web uploads are intended for files up to {MAX_UPLOAD_MB} MB. For larger genomes, large batches or long-running analyses, use the standalone Jupyter notebook.</div>",unsafe_allow_html=True)
    method=st.radio("Input method",["Upload FASTA / text file","Paste sequence(s)","Example data","NCBI fetch"],horizontal=True,key="input_method")
    records=[]
    if method=="Upload FASTA / text file":
        f=st.file_uploader("Choose FASTA or text file",type=["fa","fasta","fna","fas","txt"],accept_multiple_files=True,
                           help=f"Accepts FASTA/text files up to {MAX_UPLOAD_MB} MB per file. For larger genomes or extensive batches, use the standalone Jupyter notebook included in this package.")
        if f:
            for file in f:
                try:
                    if file.size > MAX_UPLOAD_MB * 1024 * 1024:
                        st.error(f"{file.name} exceeds the {MAX_UPLOAD_MB} MB web limit. Use the standalone Jupyter notebook for this file.")
                        continue
                    parsed=parse_sequences(file.getvalue().decode("utf-8",errors="replace"))
                    records.extend([(f"{file.name}|{n}",s) for n,s in parsed])
                except Exception as e: st.error(f"{file.name}: {e}")
    elif method=="Paste sequence(s)":
        st.caption("Paste one plain single-line sequence, wrapped plain sequence text, or one/multiple FASTA records.")
        raw=st.text_area("DNA sequence / FASTA",height=190,placeholder="ATGCGTACGTAGCTAGCTAG...\n\nor\n>sample_1\nATGCGTACG...\n>sample_2\nATGCGTACG...",key="paste_sequences")
        if raw.strip():
            try: records=parse_sequences(raw)
            except Exception as e: st.error(str(e))
    elif method=="Example data":
        example_map = {
            "Single sequence (FASTA)": "single_sequence_example.fasta",
            "Single sequence (plain one-line text)": "single_sequence_plain.txt",
            "Multi-FASTA aligned replicates": "multi_sequence_aligned.fasta",
            "Wrapped plain-text sequence": "wrapped_sequence_plain.txt",
            "Two-group combined dataset (A + B)": "two_group_combined.fasta",
            "Long sequence for sliding-window analysis": "long_sequence_example.fasta",
            "Ambiguous-base / missing-k-mer QC": "ambiguous_sequence_qc.fasta",
        }
        ex=st.selectbox("Example dataset",list(example_map),key="upload_example_choice")
        st.caption("All bundled examples are synthetic software-demonstration sequences, not biological observations.")
        example_text=read_example(example_map[ex])
        if not example_text:
            st.warning("This example is not present in the deployment. Restore the datasets folder or upload/paste a sequence.")
        else:
            st.download_button("Download selected example FASTA",example_text,
                file_name=example_map[ex],mime="text/plain",key="download_"+example_map[ex])
        if st.button("Load selected example",type="primary", disabled=not bool(example_text)):
            try:
                records=parse_sequences(example_text)
                st.session_state.records=records
                st.success(f"Loaded {len(records)} synthetic example sequence(s).")
            except Exception as e:
                st.error(str(e))
    else:
        mode=st.radio("NCBI query type",["Nucleotide accession","Gene ID","Genome interval"],horizontal=True)
        q=st.text_input("NCBI accession / Gene ID / ACCESSION:START-END",placeholder="NC_000913.3 or NC_000913.3:1000-5000")
        email=st.text_input("Email for NCBI E-utilities (recommended)")
        if st.button("Fetch sequence from NCBI",type="primary"):
            try:
                records=ncbi_fetch(q,{"Nucleotide accession":"Accession","Gene ID":"Gene ID","Genome interval":"Genome interval"}[mode],email)
                st.session_state.records=records
                st.success(f"Retrieved {len(records)} record(s).")
            except Exception as e: st.error(str(e))
    if records:
        if records != st.session_state.records:
            st.session_state["main_analysis_ready"] = False
        st.session_state.records=records
    if st.session_state.records:
        df=pd.DataFrame([{"Sequence":n,"Length (nt)":len(s),"GC (%)":round(100*(s.count("G")+s.count("C"))/max(1,sum(s.count(b) for b in "ACGT")),2),
                          "Ambiguous bases":sum(b not in "ACGT" for b in s)} for n,s in st.session_state.records])
        card_title("Input quality summary")
        m=st.columns(4)
        for col,label,value in zip(m,["Sequences","Total bp","Min length","Max length"],
            [len(df),f"{df['Length (nt)'].sum():,}",f"{df['Length (nt)'].min():,}",f"{df['Length (nt)'].max():,}"]):
            with col: st.markdown(f"<div class='metric-card'><div class='metric-label'>{label}</div><div class='metric-value'>{value}</div></div>",unsafe_allow_html=True)
        st.dataframe(df,use_container_width=True,hide_index=True)
        st.download_button("Download loaded sequences as FASTA", "\n".join(f">{n}\n{s}" for n,s in st.session_state.records),
                           file_name="DNAflexure_input.fasta",mime="text/plain")
        st.success("Input is ready.")
        run_col, help_col = st.columns([1, 2])
        with run_col:
            if st.button("▶  RUN ANALYSIS", type="primary", use_container_width=True, key="run_main_analysis"):
                st.session_state["main_analysis_ready"] = True
                st.session_state["main_analysis_requested_at"] = len(st.session_state.records)
                st.toast("Analysis is ready. Open the Results tab.", icon="🧬")
        with help_col:
            st.caption("No keyboard shortcut is required. Load sequences, then use the Run Analysis button. Results are calculated when you open the Results tab.")
    else:
        st.info("No sequences loaded yet.")

# RESULTS
with tabs[2]:
    page_head("Sequence profiles and statistical summaries","results")
    records=st.session_state.records
    if not records:
        st.info("Load one or more sequences in Upload & Analyse first.")
    elif not st.session_state.get("main_analysis_ready", False):
        st.info("Your sequences are loaded. Return to Upload & Analyse and select **RUN ANALYSIS** to prepare the Results workspace.")
    else:
        descriptors=[k for k,m in REGISTRY.items()
                     if m.get("values") or (m.get("lookup_file") and (Path(__file__).parent / m["lookup_file"]).exists())]
        selected=[]
        st.markdown("#### Descriptor selection by deformation mode")
        mode_cols=st.columns(3)
        for mode, col in zip(DEFORMATION_MODES, mode_cols):
            with col:
                available=[k for k in MODE_DESCRIPTORS.get(mode, []) if k in descriptors]
                st.markdown(f"**{mode}**")
                chosen=st.multiselect(f"{mode} descriptors", available, default=available,
                                      format_func=lambda key: REGISTRY[key]["display_name"],
                                      key=f"mode_select_{mode.lower()}")
                selected.extend(chosen)
        equal=len({len(s) for _,s in records})==1
        if not selected:
            st.warning("No descriptor selected; displaying all descriptors.")
            selected=descriptors
        st.caption(f"{len(records)} sequence(s) · {'Equal length' if equal else 'Unequal lengths'} · Positional overlays and positional inference require equal-length, biologically aligned sequences.")
        seq_table=sequence_level_table(records,selected)
        if seq_table.empty: st.warning("No sequence is long enough for the selected descriptors.")
        else:
            desc=st.selectbox("Descriptor for detailed visualization",selected)
            meta=REGISTRY[desc]
            unit=meta["units"]
            # Sequence-resolved profile line plot
            line=go.Figure()
            for name,seq in records:
                pos,val=cached_profile_sequence(seq,desc)
                line.add_trace(go.Scatter(x=pos,y=val,mode="lines+markers",name=name,
                    line=dict(width=1.4),marker=dict(size=3),connectgaps=False))
            line.update_layout(title=f"{meta['display_name']} · individual sequence profiles",
                xaxis_title="Sequence position (nt; k-mer midpoint)",yaxis_title=unit,height=430,
                template="plotly_white",legend_title="Sequence",margin=dict(l=60,r=25,t=65,b=55))
            show_plot(line,height=500)
            doi = meta.get("doi")
            doi_html = (f"<a href='https://doi.org/{doi}' target='_blank' rel='noopener'>{doi}</a>"
                        if doi else "Not supplied")
            st.markdown(
                "<div class='section-card'><div class='section-title'>Physical provenance &amp; interpretation</div>"
                f"<b>Mode:</b> {meta.get('deformation_mode','Unassigned')} &nbsp; | &nbsp; "
                f"<b>Units:</b> {meta.get('units','unspecified')}<br>"
                f"<b>Direction convention:</b> {meta.get('direction_convention',meta.get('direction','Not specified'))}<br>"
                f"<b>Source:</b> {meta.get('source_citation',meta.get('source','Not specified'))}<br>"
                f"<b>DOI:</b> {doi_html}<br>"
                f"<b>Provenance status:</b> {meta.get('provenance_status',meta.get('status','unverified'))}<br>"
                f"<b>Interpretation:</b> {meta.get('interpretation','Not specified')}<br>"
                f"<b>Limitations:</b> {meta.get('limitations',meta.get('limitation','Not specified'))}</div>",
                unsafe_allow_html=True)
            st.markdown("#### 3-Mode Comparative Profile")
            representative = {}
            for mode in DEFORMATION_MODES:
                candidates=[k for k in MODE_DESCRIPTORS.get(mode,[]) if REGISTRY[k].get("values")]
                if candidates:
                    default_key = {"Bending":"dnase1_bendability","Twisting":"twist_dispersion",
                                   "Stretching":"axial_stiffness"}.get(mode,candidates[0])
                    if default_key not in candidates: default_key=candidates[0]
                    representative[mode]=st.selectbox(
                        f"{mode} representative descriptor", candidates,
                        index=candidates.index(default_key),
                        format_func=lambda key: REGISTRY[key]["display_name"],
                        key=f"representative_{mode.lower()}")
            if len(representative)==3:
                from dnaflex_visuals import plot_multimode_profile
                fig3=plot_multimode_profile(records[0][1], REGISTRY, representative,
                    title=f"3-Mode comparative profile · {records[0][0]}")
                st.pyplot(fig3, use_container_width=True)
                st.download_button("Download 3-mode figure (600 dpi PNG)",
                    data=fig_bytes(fig3,"png"),file_name="DNAflexure_3mode_profile.png",mime="image/png")
                plt.close(fig3)
            st.markdown("#### Stretching Dual-Regime Comparison")
            stretch_keys=[k for k in MODE_DESCRIPTORS.get("Stretching",[]) if REGISTRY[k].get("values")]
            if "axial_stiffness" in stretch_keys and "stacking_energy_kilchherr" in stretch_keys:
                stretch_record=st.selectbox("Sequence for dual-regime plot",
                    range(len(records)),format_func=lambda i: records[i][0],key="stretch_record_index")
                try:
                    figstretch=plot_stretching_dual_regime(records[stretch_record][1],REGISTRY)
                    st.pyplot(figstretch,use_container_width=True)
                    st.download_button("Download dual-regime figure (600 dpi PNG)",
                        data=fig_bytes(figstretch,"png"),file_name="DNAflexure_stretching_dual_regime.png",mime="image/png")
                    plt.close(figstretch)
                except Exception as exc:
                    st.warning(f"Stretching comparison unavailable: {exc}")
            else:
                st.info("Both local axial stiffness and Kilchherr stacking-energy lookup tables are required for this view.")
            st.markdown("<div class='section-card'><div class='section-title'>Across-sequence distributions</div>Each point/box/violin represents sequence-level values. These plots summarise between-sequence variation; they do not treat adjacent k-mer positions as independent replicates.</div>",unsafe_allow_html=True)
            sub=seq_table[seq_table.Descriptor==desc]
            distribution_rows=[]
            for name,seq in records:
                _,raw_values=cached_profile_sequence(seq,desc)
                raw_values=raw_values[np.isfinite(raw_values)]
                # Deterministic thinning is for plotting only; all reported summary statistics use every resolved k-mer.
                if len(raw_values)>5000:
                    raw_values=raw_values[np.linspace(0,len(raw_values)-1,5000,dtype=int)]
                distribution_rows.extend({"Sequence":name,"Lookup_value":float(v)} for v in raw_values)
            dist_df=pd.DataFrame(distribution_rows)
            a,b,c=st.columns(3)
            with a: show_plot(px.box(dist_df,x="Sequence",y="Lookup_value",points="outliers",title="Within-sequence lookup distribution"),height=430)
            with b: show_plot(px.violin(dist_df,x="Sequence",y="Lookup_value",box=True,points=False,title="Within-sequence violin distributions"),height=430)
            with c: show_plot(px.box(sub,x="Descriptor",y="Mean",points="all",hover_name="Sequence",title="Per-sequence mean values"),height=430)
            st.caption("Distribution plots display individual resolved k-mer lookup values. Adjacent k-mers are spatially dependent; these plots are descriptive and are not used as independent replicates for hypothesis testing. Plot-only thinning is deterministic when a sequence contains more than 5,000 resolved values; summary statistics use all values.")
            st.markdown("#### Sequence-level descriptor statistics")
            st.dataframe(seq_table,use_container_width=True,hide_index=True)
            if equal and len(records)>1:
                # Descriptive pointwise mean ± SD, not inferential tests for a single cohort.
                pos=cached_profile_sequence(records[0][1],desc)[0]
                mat=np.vstack([cached_profile_sequence(s,desc)[1] for _,s in records])
                mean=np.nanmean(mat,axis=0); sd=np.nanstd(mat,axis=0,ddof=1) if len(records)>1 else np.full(len(pos),np.nan)
                band=go.Figure()
                band.add_trace(go.Scatter(x=np.r_[pos,pos[::-1]],y=np.r_[mean+sd,(mean-sd)[::-1]],fill="toself",
                    fillcolor="rgba(22,133,216,.15)",line=dict(width=0),name="±1 SD"))
                band.add_trace(go.Scatter(x=pos,y=mean,mode="lines",name="Mean profile",line=dict(color="#1677B8",width=2.5)))
                band.update_layout(title="Across-sequence mean profile ± SD (descriptive)",xaxis_title="Sequence position (nt; k-mer midpoint)",
                    yaxis_title=unit,template="plotly_white",height=390)
                show_plot(band,height=440)
                st.caption("Mean ± SD is descriptive. No p-values are reported for a single cohort without a defined comparison group.")
            # export tables
            csv=seq_table.to_csv(index=False).encode()
            st.download_button("Download sequence-level statistics (CSV)",csv,file_name="DNAflexure_sequence_statistics.csv",mime="text/csv")

# ADVANCED
with tabs[3]:
    page_head("Advanced comparative and long-sequence analysis","advanced")
    mode=st.radio("Advanced workflow",["Two-sample comparison","Sliding-window analysis"],horizontal=True)
    if mode=="Two-sample comparison":
        st.markdown("<div class='section-card'><div class='section-title'>Two independent sequence groups</div>Compare two sets of aligned sequences. FASTA records are treated as independent units only when they represent independent biological or technical replicates. Sequence logos are shown only for equal-length, positionally aligned records; they summarize nucleotide frequency, not mechanical flexibility.</div>",unsafe_allow_html=True)
        demo_col, note_col = st.columns([1,2])
        with demo_col:
            literature_choice = st.selectbox("Load a literature sequence set", [
                "CAP: sharper vs less-sharp protein-bound kink variants",
                "p53: Con1 lower vs Con2/Con3 higher cooperativity",
                "p53: higher vs lower relative-affinity constructs (Vyas 2017)",
                "Stretching: poly(dA):poly(dT) vs d(CGG) motif constructs",
                "Synthetic QC replicates (software testing only)",
                "Custom user-provided sequences"], key="literature_demo_choice")
            if st.button("Load selected sequence set",type="primary",use_container_width=True):
                if literature_choice.startswith("CAP"):
                    fa="CAP_sharp_kink_group.fasta"; fb="CAP_less_sharp_kink_group.fasta"
                elif literature_choice.startswith("p53: higher"):
                    fa="p53_high_affinity_GGG_GGG.fasta"; fb="p53_lower_affinity_GGG_TA8_GGG.fasta"
                elif literature_choice.startswith("p53"):
                    fa="p53_lower_cooperativity_Con1.fasta"; fb="p53_higher_cooperativity_Con2_Con3.fasta"
                elif literature_choice.startswith("Stretching"):
                    fa="stretching_high_reported_stretch_rigidity.fasta"; fb="stretching_lower_reported_stretch_rigidity.fasta"
                elif literature_choice.startswith("Synthetic"):
                    fa="sample_A_control_replicates.fasta"; fb="sample_B_treatment_replicates.fasta"
                else:
                    fa=fb=None
                data_a = read_example(fa) if fa else ""
                data_b = read_example(fb) if fb else ""
                missing = [n for n, data in ((fa, data_a), (fb, data_b)) if n and not data]
                st.session_state["advanced_a"] = data_a
                st.session_state["advanced_b"] = data_b
                st.session_state["two_sample_literature_variants"] = bool(
                    fa and fb and data_a and data_b and not literature_choice.startswith("Synthetic")
                )
                if missing:
                    st.session_state["advanced_example_warning"] = (
                        "The selected example file(s) are missing from this deployment: "
                        + ", ".join(missing)
                        + ". Add the corresponding FASTA files from datasets/ to the GitHub repository, "
                          "or paste/upload the sequences manually. The app remains available."
                    )
                else:
                    st.session_state.pop("advanced_example_warning", None)
                st.session_state.pop("two_result",None)
                st.session_state.pop("two_publication_bundle",None)
                st.rerun()
        with note_col:
            st.caption("Literature-derived sets are published sequence variants/constructs, not biological replicate cohorts. Use profile overlays and descriptive plots; do not interpret sequence-level p-values as biological inference. See Documentation → Literature datasets for source-specific limitations.")
        if st.session_state.get("advanced_example_warning"):
            st.warning(st.session_state["advanced_example_warning"])
        ca,cb=st.columns(2)
        with ca:
            st.markdown("**GROUP A**")
            raw_a=st.text_area("Group A sequences",height=170,key="advanced_a",placeholder=">A_rep1\nATGCG...\n>A_rep2\nATGCG...")
            up_a=st.file_uploader("Or upload Group A FASTA",type=["fa","fasta","fna","txt"],key="advanced_upload_a")
        with cb:
            st.markdown("**GROUP B**")
            raw_b=st.text_area("Group B sequences",height=170,key="advanced_b",placeholder=">B_rep1\nATGCA...\n>B_rep2\nATGCA...")
            up_b=st.file_uploader("Or upload Group B FASTA",type=["fa","fasta","fna","txt"],key="advanced_upload_b")
        independent_replicates = st.checkbox("I confirm each FASTA record is an independent biological/technical replicate", value=False, key="two_independent_replicates")
        if st.session_state.get("two_sample_literature_variants", False):
            st.info("Literature variant/construct set selected: inferential testing is disabled because these records are not independent replicates.")
        try:
            if up_a and up_a.size > MAX_UPLOAD_MB * 1024 * 1024:
                raise ValueError(f"Group A file exceeds {MAX_UPLOAD_MB} MB. Use the standalone notebook for larger inputs.")
            if up_b and up_b.size > MAX_UPLOAD_MB * 1024 * 1024:
                raise ValueError(f"Group B file exceeds {MAX_UPLOAD_MB} MB. Use the standalone notebook for larger inputs.")
            ra=parse_sequences(up_a.getvalue().decode() if up_a else raw_a) if (up_a or raw_a.strip()) else []
            rb=parse_sequences(up_b.getvalue().decode() if up_b else raw_b) if (up_b or raw_b.strip()) else []
        except Exception as e:
            ra=[]; rb=[]; st.error(str(e))
        if ra and rb:
            desc=st.selectbox("Descriptor",list(REGISTRY),key="two_desc")
            if st.button("Run two-sample analysis",type="primary"):
                try:
                    level=pd.concat([sequence_level_table(ra,[desc]).assign(Group="A"),
                                     sequence_level_table(rb,[desc]).assign(Group="B")],ignore_index=True)
                    groups={n:"A" for n,_ in ra}; groups.update({n:"B" for n,_ in rb})
                    combined=[(f"A|{n}",s) for n,s in ra]+[(f"B|{n}",s) for n,s in rb]
                    group_map={f"A|{n}":"A" for n,_ in ra}; group_map.update({f"B|{n}":"B" for n,_ in rb})
                    literature_only=st.session_state.get("two_sample_literature_variants", False)
                    if literature_only or not independent_replicates:
                        level=pd.concat([sequence_level_table(ra,[desc]).assign(Group="A"),
                                         sequence_level_table(rb,[desc]).assign(Group="B")],ignore_index=True)
                        tests=pd.DataFrame([{"Descriptor":desc,"Inference":"Not performed: independent replicate design not confirmed"}])
                    else:
                        level,tests=group_summary_tests(combined,group_map,[desc])
                    st.session_state["two_result"]=(ra,rb,desc,level,tests,literature_only or not independent_replicates)
                    st.session_state.pop("two_publication_bundle",None)
                except Exception as e: st.error(str(e))
            if "two_result" in st.session_state:
                ra0,rb0,d,level,tests,inference_suppressed=st.session_state["two_result"]
                st.markdown("#### Sequence-level comparison")
                st.warning("Statistical tests assume independent replicate sequences. Literature sequence variants and designed oligonucleotide constructs are not independent biological replicates. For these bundled literature sets, treat p-values, confidence intervals and effect sizes as descriptive/exploratory only; the published experimental endpoints must be interpreted from their original studies.")
                # Replicate-level distributions: each dot is one sequence record, not one k-mer.
                if "Group" in level.columns and "Mean" in level.columns:
                    dist_level=level.copy()
                    dist_fig=px.violin(dist_level,x="Group",y="Mean",color="Group",box=True,points="all",
                        color_discrete_map={"A":"#2463A6","B":"#C23B55"},
                        hover_data=["Sequence","Length_nt"],
                        title=f"Per-sequence mean descriptor values · {REGISTRY[d]['display_name']}")
                    dist_fig.update_yaxes(title=f"Per-sequence mean ({REGISTRY[d]['units']})")
                    show_plot(dist_fig,height=430)
                    st.caption("Each point represents one sequence record. This is the inferential sampling level used for the sequence-level group tests; individual overlapping k-mers are not counted as independent replicates.")
                st.dataframe(level,use_container_width=True,hide_index=True)
                st.dataframe(tests,use_container_width=True,hide_index=True)
                if len({len(s) for _,s in ra0+rb0})==1:
                    posdf,mat_a,mat_b=positional_two_group(ra0,rb0,d)
                    if inference_suppressed:
                        posdf=posdf.drop(columns=[c for c in ["Welch_p","Welch_q_BH"] if c in posdf.columns])
                    st.markdown("#### Position-wise descriptor comparison")
                    fig=go.Figure()
                    for dat,label,color in [(mat_a,"Group A","#2463A6"),(mat_b,"Group B","#C23B55")]:
                        mean=np.nanmean(dat,axis=0)
                        sd=np.nanstd(dat,axis=0,ddof=1) if dat.shape[0]>1 else np.full(dat.shape[1],np.nan)
                        x=posdf.Position_nt.to_numpy()
                        fig.add_trace(go.Scatter(x=np.r_[x,x[::-1]],y=np.r_[mean+sd,(mean-sd)[::-1]],
                            fill="toself",fillcolor=("rgba(36,99,166,.12)" if label=="Group A" else "rgba(194,59,85,.12)"),
                            line=dict(width=0),hoverinfo="skip",showlegend=False))
                        fig.add_trace(go.Scatter(x=x,y=mean,mode="lines",name=f"{label} mean ± SD",
                            line=dict(color=color,width=2.8)))
                    fig.update_layout(title=f"{REGISTRY[d]['display_name']} | group profiles",
                        xaxis_title="Aligned sequence position (nt; k-mer midpoint)",
                        yaxis_title=REGISTRY[d]["units"])
                    show_plot(fig,height=500)

                    effect=go.Figure()
                    effect.add_hline(y=0,line=dict(color="#263449",width=1.5,dash="dash"))
                    effect.add_trace(go.Scatter(x=posdf.Position_nt,y=posdf.Difference_B_minus_A,
                        mode="lines",name="B − A",line=dict(color="#6B4FA1",width=2.8),
                        customdata=(np.c_[posdf.Welch_q_BH,posdf.Difference_CI95_low,posdf.Difference_CI95_high]
                                    if "Welch_q_BH" in posdf.columns else np.c_[posdf.Difference_CI95_low,posdf.Difference_CI95_high]),
                        hovertemplate=("Position: %{x:.1f} nt<br>B − A: %{y:.4g}<br>BH q: %{customdata[0]:.3g}<br>95% CI: %{customdata[1]:.4g} to %{customdata[2]:.4g}<extra></extra>"
                                       if "Welch_q_BH" in posdf.columns else "Position: %{x:.1f} nt<br>B − A: %{y:.4g}<br>95% CI: %{customdata[0]:.4g} to %{customdata[1]:.4g}<extra></extra>")))
                    effect.update_layout(title="Position-wise effect size (Group B − Group A)",
                        xaxis_title="Aligned sequence position (nt; k-mer midpoint)",
                        yaxis_title=f"Difference ({REGISTRY[d]['units']})")
                    show_plot(effect,height=390)

                    st.markdown("#### Sequence logos | nucleotide composition")
                    st.caption("These are aligned per-position nucleotide-frequency logos, not information-content logos and not mechanical-flexibility predictions. The signed logo reports the change in frequency (Group B − Group A).")
                    logo_end_default=min(60,len(ra0[0][1]))
                    logo_range=st.slider("Logo position range (nt)",min_value=1,max_value=len(ra0[0][1]),
                                         value=(1,logo_end_default),key="logo_position_range")
                    logo_a,logo_b=st.columns(2)
                    try:
                        with logo_a:
                            st.pyplot(logo_figure([s for _,s in ra0],"Group A · nucleotide frequency",
                                start=logo_range[0],end=logo_range[1]),use_container_width=True)
                        with logo_b:
                            st.pyplot(logo_figure([s for _,s in rb0],"Group B · nucleotide frequency",
                                start=logo_range[0],end=logo_range[1]),use_container_width=True)
                        st.markdown("**Signed nucleotide-frequency difference**")
                        st.pyplot(logo_figure([], "Group B − Group A",
                            difference=difference_matrix([s for _,s in ra0],[s for _,s in rb0]),
                            start=logo_range[0],end=logo_range[1]),use_container_width=True)
                        plt.close("all")
                    except Exception as logo_error:
                        st.warning(f"Sequence logos could not be rendered: {logo_error}")

                    st.dataframe(posdf,use_container_width=True,hide_index=True)
                    st.download_button("Download position-wise statistics CSV",posdf.to_csv(index=False).encode(),
                        file_name="DNAflexure_positionwise_statistics.csv",mime="text/csv")
                    if not inference_suppressed and st.button("Prepare publication figure bundle",type="secondary"):
                        try:
                            with st.spinner("Generating vector and high-resolution figures for all descriptors..."):
                                st.session_state["two_publication_bundle"]=comparison_publication_bundle(ra0,rb0)
                        except Exception as export_error:
                            st.warning(f"Publication figure export unavailable: {export_error}")
                    if not inference_suppressed and "two_publication_bundle" in st.session_state:
                        st.download_button("Download publication-ready comparison figures (PDF, SVG, TIFF 600 dpi, PNG) + statistics",
                            st.session_state["two_publication_bundle"],
                            file_name="DNAflexure_two_group_publication_figures.zip",mime="application/zip")
                else:
                    st.warning("Position-wise testing skipped: all records must have equal length and aligned coordinates.")
                st.download_button("Download sequence-level statistics CSV",level.to_csv(index=False).encode(),
                    file_name="DNAflexure_two_group_sequence_statistics.csv",mime="text/csv")
    else:
        st.markdown("<div class='section-card'><div class='section-title'>Sliding-window averaging for long DNA sequences</div>Each native k-mer value is assigned to its midpoint coordinate. For each window, the displayed value is the arithmetic mean of all resolved k-mer values whose midpoints fall inside that window. This is distinct from the unsmoothed default profile.</div>",unsafe_allow_html=True)
        win_records=st.session_state.records
        raw=st.text_area("Paste equal-length long sequences (FASTA or plain sequence)",height=140,key="window_text",
                         placeholder=">long_1\nATGCG...\n>long_2\nATGCA...")
        upload=st.file_uploader("Or upload multi-FASTA",type=["fa","fasta","fna","txt"],key="window_upload")
        try:
            if upload and upload.size > MAX_UPLOAD_MB * 1024 * 1024:
                raise ValueError(f"Uploaded file exceeds {MAX_UPLOAD_MB} MB. Use the standalone notebook for larger inputs.")
            if upload: win_records=parse_sequences(upload.getvalue().decode())
            elif raw.strip(): win_records=parse_sequences(raw)
        except Exception as e:
            win_records=[]; st.error(str(e))
        if win_records:
            lens={len(s) for _,s in win_records}
            if len(lens)>1: st.error("All sequences must have the same length for direct positional comparison.")
            else:
                desc=st.selectbox("Descriptor",list(REGISTRY),key="window_desc")
                maxw=len(win_records[0][1])
                c1,c2=st.columns(2)
                with c1:
                    window=st.number_input("Window size (nt)",min_value=1,max_value=maxw,value=min(DEFAULT_WINDOW_NT,maxw),step=1)
                with c2:
                    step=st.number_input("Step size (nt)",min_value=1,max_value=maxw,value=min(DEFAULT_STEP_NT,maxw),step=1)
                show_individual=st.toggle("Show individual sequence profiles",value=SHOW_INDIVIDUAL_WINDOW_TRACES,
                                          help="Off by default. The main plot shows the across-sequence mean and ±1 SD band.")
                if st.button("▶  RUN WINDOW ANALYSIS",type="primary",use_container_width=True):
                    try:
                        win=cached_window_profiles(win_records,desc,int(window),int(step))
                        st.session_state["window_result"]=(win,desc,int(window),int(step),show_individual)
                    except Exception as e: st.error(str(e))
        if "window_result" in st.session_state:
            win,desc,window,step,show_individual=st.session_state["window_result"]
            summary=(win.groupby(["Window_start_nt","Window_end_nt","Window_midpoint_nt"],as_index=False)
                       .agg(Mean_property=("Mean_property","mean"),SD_between_sequences=("Mean_property","std"),
                            Sequence_count=("Mean_property","count"),Resolved_steps=("Resolved_steps","sum")))
            fig=go.Figure()
            if show_individual:
                for seq_name,sub in win.groupby("Sequence",sort=False):
                    fig.add_trace(go.Scatter(x=sub.Window_midpoint_nt,y=sub.Mean_property,mode="lines",
                        name=seq_name,line=dict(width=1.0,color="#AAB7C8"),opacity=.48,showlegend=False,
                        hovertemplate=f"{seq_name}<br>Position: %{{x}} nt<br>Window mean: %{{y:.4g}}<extra></extra>"))
            x=summary.Window_midpoint_nt.to_numpy(float); mu=summary.Mean_property.to_numpy(float)
            sd=summary.SD_between_sequences.fillna(0).to_numpy(float)
            fig.add_trace(go.Scatter(x=np.r_[x,x[::-1]],y=np.r_[mu+sd,(mu-sd)[::-1]],
                fill="toself",fillcolor="rgba(23,107,135,0.16)",line=dict(width=0),
                hoverinfo="skip",name="Across-sequence ±1 SD",showlegend=True))
            fig.add_trace(go.Scatter(x=x,y=mu,mode="lines",name="Across-sequence mean",
                line=dict(color="#176B87",width=3.4),
                customdata=np.c_[sd,summary.Sequence_count],
                hovertemplate="Position: %{x:.1f} nt<br>Mean: %{y:.5g}<br>Across-sequence SD: %{customdata[0]:.4g}<br>Sequences: %{customdata[1]}<extra></extra>"))
            fig.update_layout(title=f"{REGISTRY[desc]['display_name']} · {window}-nt window, {step}-nt step",
                xaxis_title="Window midpoint (nt)",yaxis_title=f"Mean window property ({REGISTRY[desc]['units']})")
            show_plot(fig,height=500)
            st.caption("The solid curve is the mean across sequences at each window position. The shaded band is ±1 SD across sequences; it is descriptive variation, not a confidence interval.")
            st.dataframe(summary,use_container_width=True,hide_index=True)
            with st.expander("View individual sequence-level window values"):
                st.dataframe(win,use_container_width=True,hide_index=True)
            st.download_button("Download individual and summary window profiles (CSV)",win.to_csv(index=False).encode(),
                file_name="DNAflexure_sliding_window_profiles.csv",mime="text/csv")
            st.download_button("Download across-sequence mean profile (CSV)",summary.to_csv(index=False).encode(),
                file_name="DNAflexure_window_mean_profile.csv",mime="text/csv")

# DOCUMENTATION
with tabs[4]:
    page_head("Scientific documentation and descriptor provenance","docs")
    st.markdown("## 1. Scope and intended use")
    st.write("DNAflexure is a lookup-based sequence profiling platform for sequence-encoded B-DNA mechanical and curvature-associated descriptors. It maps every overlapping di- or trinucleotide to its supplied lookup value. It does not perform molecular dynamics, calculate an elastic tensor, reconstruct a complete 3D DNA trajectory, or produce a universal flexibility score.")
    st.markdown("## 2. Descriptor registry")
    doc=pd.DataFrame([{"Descriptor":n,"Description":m["display_name"],"k-mer":m["k"],"Units":("arbitrary units (a.u.)" if n in ("DNaseI","NPP") else m["units"]),
        "Direction":m["direction"],"Evidence/provenance status":m["status"],"Source":m["source"],"DOI":m.get("doi","")} for n,m in REGISTRY.items()])
    st.dataframe(doc,use_container_width=True,hide_index=True)
    st.markdown("## 3. Complete lookup tables")
    st.caption("All values are the bundled lookup values; the software does not rescale them.")
    lookup=[]
    for n,m in REGISTRY.items():
        with st.expander(f"{n} · {m['display_name']} · {len(m['values'])} entries"):
            df=pd.DataFrame([{"k-mer":k,"Lookup value":v} for k,v in sorted(m["values"].items())])
            st.dataframe(df,use_container_width=True,hide_index=True)
            for k,v in sorted(m["values"].items()): lookup.append({"Descriptor":n,"k-mer":k,"Lookup value":v,"Units":("a.u." if n in ("DNaseI","NPP") else m["units"])})
    lookup_df=pd.DataFrame(lookup)
    st.download_button("Download all 176 lookup entries (CSV)",lookup_df.to_csv(index=False).encode(),
                       file_name="DNAflexure_all_lookup_tables.csv",mime="text/csv")
    st.markdown("## 4. Calculation and coordinate convention")
    st.latex(r"P_i=T_k(s_i s_{i+1}\ldots s_{i+k-1}),\quad i=1,\ldots,L-k+1")
    st.write("For a sequence of length L and k-mer order k, the profile contains L−k+1 overlapping lookup values. Coordinates are assigned to the midpoint of each k-mer (1-based). A dinucleotide profile has L−1 points; a trinucleotide profile has L−2 points. Ambiguous IUPAC-containing k-mers are missing (NaN), not zero. U is converted to T. No smoothing, interpolation or window averaging is applied to the default profile.")
    st.markdown("## 5. Statistical analysis")
    st.markdown("### Descriptive, multi-sequence analysis")
    st.write("For each sequence and descriptor, DNAflexure calculates the mean, SD, median, interquartile range, resolved k-mer count and missing count. Line plots show sequence-specific profiles. Boxplots and violin plots summarize the distribution of sequence-level means. When equal-length aligned records are supplied, the application also reports a position-wise mean profile with ±1 SD as a descriptive visualization.")
    st.markdown("### Two-group analysis")
    st.write("Inferential testing is suppressed unless the user explicitly confirms that each record is an independent biological or technical replicate. Literature sequence variants and designed constructs are descriptive panels, not replicate cohorts. When the design is confirmed, sequence-level descriptor means are compared using Welch's two-sample t-test and the Mann–Whitney U test. Hedges' g reports standardized mean difference (Group B − Group A). For equal-length, coordinate-aligned sequences, pointwise Welch tests are additionally calculated at each k-mer midpoint and adjusted across positions using Benjamini–Hochberg FDR.")
    st.markdown("### Assumptions and cautions")
    st.write("Do not treat adjacent k-mer positions as independent biological replicates. Position-wise tests are exploratory and do not model spatial autocorrelation. Equal sequence length does not establish homology or positional alignment. Replicate independence, matching genomic regions, strand orientation and biological design must be established by the user. Mann–Whitney tests distributional/rank differences and is not automatically a test of medians. A non-significant result is not evidence of equivalence.")
    st.markdown("### Sequence-logo interpretation")
    st.write("For equal-length, positionally aligned sequences, the two-sample page displays Group A and Group B nucleotide-frequency logos and a signed frequency-difference logo (B − A). These are composition visualizations, not information-content logos and not DNA mechanical-property predictions. They are meaningful only when sequences share a biologically defensible positional alignment and orientation. A position-range selector is provided to inspect local regions at readable resolution.")
    st.markdown("### Literature-derived sequence datasets")
    st.write("The Literature datasets folder contains CAP primary-kink variants, p53 CWWG response-element variants, and repeat-motif constructs used in published DNA-mechanics studies. Each FASTA is accompanied by a manifest specifying whether the sequence was explicitly printed in the article or reconstructed from a published motif notation. These are not biological replicate cohorts.")
    st.write("CAP: Chen et al. (2006), J Mol Biol, DOI 10.1016/j.jmb.2005.11.059. The T6G7 and C6G7 steps show sharper protein-bound kinks than A6G7 and G6G7 in the reported crystal structures.")
    st.write("p53: Beno et al. (2011), Nucleic Acids Res 39:1919–1932, DOI 10.1093/nar/gkq1044. Con1 (CATG) has relatively low cooperativity; Con2 (CTAG) and Con3 (CAAG) show high cooperativity in contiguous half-site constructs. Do not label these as universally high/low affinity without preserving construct and oligomeric context.")
    st.write("Stretching: Bomble & Case (2008), Biopolymers 89:722–731, DOI 10.1002/bip.21000. Published computational estimates are reported for poly(dA):poly(dT), d(GACT), and d(CGG) constructs. The repeat sequences in the FASTA are reconstructed from motif notation, not copied as exact oligo strings from the article body.")
    st.markdown("### Lookup-table provenance audit")
    st.write("DNase I trinucleotide values have a direct literature basis in Brukner et al. (1995), although the scale is a cleavage-derived bending-propensity proxy. NPP's biological context is supported by Satchwell et al. (1986), but the exact 64-entry numeric mapping in this package has not been independently reproduced. Beno et al. (2011) support sequence-dependent twist fluctuations, but do not by themselves validate the complete 16-entry twistDisp table. Marin-Gonzalez et al. (2019) support a crookedness-based sequence-dependent stretch-modulus model, but the exact 16 legacy stiffness entries in pN/Å are not shown to be the paper's published lookup table. The supplied numeric values are preserved, but the latter tables must be treated as legacy/unverified until their exact source and transformation are established.")
    st.write("A more recent complementary resource is Slaníková et al. (2025), J Chem Inf Model 65:9208–9229, DOI 10.1021/acs.jcim.5c00576, with a 107-DNA-oligomer hexamer set and sequence-dependent shape/stiffness parameters. The model data are openly deposited at Zenodo DOI 10.5281/zenodo.15575888; this is an MD-derived resource, not an experimental sequence-affinity dataset.")
    st.markdown("### Synthetic example datasets")
    st.write("The examples folder contains a single FASTA sequence, a single-line plain-text sequence, wrapped plain text, equal-length multi-FASTA replicates, two synthetic comparison groups, a combined two-group FASTA, a 10-kb long sequence for sliding-window analysis, and an ambiguity-containing sequence for missing-k-mer quality-control testing. Every bundled example is synthetic and must not be used as biological evidence.")
    st.markdown("### Figure standards and export")
    st.write("Interactive figures use Arial-family typography, consistent axis hierarchy, stronger profile lines, uncluttered grids and responsive layouts. The two-group workflow also provides publication-oriented PDF and SVG vector figures, 600-dpi TIFF and PNG, plus a CSV of position-wise statistics. These visual settings improve readability but do not alter the underlying descriptor values or statistical models.")
    st.markdown("### Multiple groups")
    st.write("The analysis core supports sequence-level Kruskal–Wallis omnibus testing for three or more groups; the current interactive comparison page exposes the two-group workflow. A significant omnibus test requires appropriately planned post-hoc comparisons before identifying differing groups.")
    st.markdown("## 6. Sliding-window analysis")
    st.write("For each window [a,b], DNAflexure averages all resolved native k-mer values whose midpoint coordinates fall within that interval. Default window size is 10 nt and default step size is 1 nt. This is a user-selected summary of the native profile, not a physical property at a new molecular resolution. Window size and step must be reported with any result. All sequences must be equal length for direct overlays.")
    st.markdown("## 7. Descriptor-specific interpretation and limitations")
    for n,m in REGISTRY.items():
        with st.expander(f"{n}: interpretation, provenance and limitation"):
            st.write(m["interpretation"])
            st.write("**Limitation:** "+m["limitation"])
            st.write("**Source:** "+m["source"])
            if m.get("doi"): st.write("**DOI:** "+m["doi"])
    st.markdown("## 8. Units and important distinctions")
    st.write("DNase I and NPP are displayed in arbitrary units (a.u.). NPP is a nucleosome-associated sequence-preference proxy, not a direct elastic bending modulus. Twist-dispersion values are in degrees as supplied and should not be called a torsional modulus. Axial stretching stiffness is a local dinucleotide-step stiffness in pN/Å as represented in the supplied registry; it is not the effective stretch modulus of an entire DNA molecule (commonly expressed in pN). Wedge values are angular magnitudes in degrees and do not contain the full directional geometry required for a 3D curvature reconstruction.")
    st.markdown("## 9. References")
    refs=[
    "Brukner I, Sánchez R, Suck D, Pongor S. Sequence-dependent bending propensity of DNA as revealed by DNase I: parameters for trinucleotides. EMBO J. 1995;14:1812–1818. DOI: 10.1002/j.1460-2075.1995.tb07169.x.",
    "Satchwell SC, Drew HR, Travers AA. Sequence periodicities in chicken nucleosome core DNA. J Mol Biol. 1986;191:659–675. DOI: 10.1016/0022-2836(86)90452-3.",
    "Olson WK et al. DNA sequence-dependent deformability deduced from protein–DNA crystal complexes. PNAS. 1998;95:11163–11168. DOI: 10.1073/pnas.95.19.11163.",
    "Heddi B et al. Intrinsic flexibility of B-DNA: the experimental TRX scale. Nucleic Acids Res. 2010;38:1034–1047. DOI: 10.1093/nar/gkp962.",
    "Bolshoy A et al. Curved DNA without A-A: experimental estimation of all 16 DNA wedge angles. PNAS. 1991;88:2312–2316. DOI: 10.1073/pnas.88.6.2312.",
    "Kilchherr F et al. Single-molecule dissection of stacking forces in DNA. Science. 2016;353:aaf5508. DOI: 10.1126/science.aaf5508.",
    "Marin-Gonzalez A et al. DNA crookedness regulates DNA mechanical properties at short length scales. Phys Rev Lett. 2019;122:048102. DOI: 10.1103/PhysRevLett.122.048102.",
    "Beno I et al. Sequence-dependent cooperative binding of p53 to DNA targets and its relationship to the structural properties of the DNA targets. Nucleic Acids Res. 2011;39:1919–1932. DOI: 10.1093/nar/gkq1044.",
    "Travers A. The structural basis of DNA flexibility. Phil Trans R Soc A. 2004;362:1423–1438. DOI: 10.1098/rsta.2004.1390."]
    for i,r in enumerate(refs,1): st.write(f"{i}. {r}")
    st.markdown("## 10. Reproducibility")
    st.write("The lookup values are retained from the supplied DNAflexure package. The descriptor registry is stored in descriptors.yaml. The standalone notebook included with this release implements the same profile, descriptive statistics, two-group testing and sliding-window calculations without requiring the Streamlit interface.")

st.markdown("<hr><div class='small-muted'>DNAflexure · Independent sequence-encoded descriptor profiles · No aggregate flexibility score</div>",unsafe_allow_html=True)
