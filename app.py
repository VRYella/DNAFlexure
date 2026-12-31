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
    results_publication_bundle, plot_multimode_profile, plot_stretching_dual_regime, polish_plotly, fig_to_bytes,
    comparative_profile_matrix, comparative_heatmap_figure, comparative_cluster_figure,
    comparative_pca_figure, comparative_overview_figure, comparative_publication_bundle)
from dnaflex_analysis import (REGISTRY, MODE_DESCRIPTORS, DEFORMATION_MODES, parse_sequences, profile_sequence, sequence_level_table,
    group_summary_tests, positional_two_group, sliding_window_profiles, bh_adjust, available_descriptors, predict_loopseq_c0)
from ui_config import (APP_CSS, COLOR_INK, COLOR_MUTED, COLOR_GRID, COLOR_MEAN, COLOR_BAND, MODE_COLORS, APP_TITLE, APP_ICON, APP_LAYOUT, APP_INITIAL_SIDEBAR,
    PLOT_HEIGHT, PLOT_LINE_WIDTH, DEFAULT_WINDOW_NT, DEFAULT_STEP_NT,
    SHOW_INDIVIDUAL_WINDOW_TRACES, MAX_UPLOAD_MB, COLOR_A, COLOR_B, COLOR_DIFFERENCE, CACHE_MAX_ENTRIES,
    HOME_MODE_CONTENT, HOME_PRINCIPLE_TEXT, HOME_IMAGE_CAPTION, HOME_FEATURES)

st.set_page_config(page_title=APP_TITLE, page_icon=APP_ICON, layout=APP_LAYOUT, initial_sidebar_state=APP_INITIAL_SIDEBAR)

# Shared scientific visual system: neutral surfaces, consistent typography and restrained teal navigation.
st.markdown(APP_CSS,unsafe_allow_html=True)
st.markdown("<header class='hero'><span class='brand'>DNAflexure</span><span class='tag'>A computational platform for sequence-encoded mechanical flexibility of B-DNA</span></header>",unsafe_allow_html=True)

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

@st.cache_data(max_entries=CACHE_MAX_ENTRIES, show_spinner=False)
def cached_profile_sequence(sequence, descriptor):
    return profile_sequence(sequence, descriptor)

@st.cache_data(max_entries=CACHE_MAX_ENTRIES, show_spinner=False)
def cached_predict_loopseq_c0(sequence):
    return predict_loopseq_c0(sequence)

@st.cache_data(max_entries=CACHE_MAX_ENTRIES, show_spinner=False)
def cached_sequence_level_table(records, descriptors):
    return sequence_level_table(records, descriptors)

@st.cache_data(max_entries=CACHE_MAX_ENTRIES, show_spinner=False)
def cached_positional_two_group(records_a, records_b, descriptor):
    return positional_two_group(records_a, records_b, descriptor)

@st.cache_data(max_entries=CACHE_MAX_ENTRIES, show_spinner=False)
def cached_window_profiles(records, descriptor, window_nt, step_nt):
    return sliding_window_profiles(records, descriptor, window_nt, step_nt)

PLOT_COLORS = {"A":COLOR_A,"B":COLOR_B,"difference":COLOR_DIFFERENCE, **{k.lower():v for k,v in MODE_COLORS.items()}}

def polish_figure(fig, height=PLOT_HEIGHT):
    return polish_plotly(fig, height=height)

def show_plot(fig, height=PLOT_HEIGHT, key=None):
    polish_figure(fig, height=height)
    st.plotly_chart(fig, width="stretch", key=key,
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

    # Self-contained fallback examples are explicitly synthetic and keep the tutorial usable.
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

tabs=st.tabs(["🏠 Home", "📥 Upload & Analyse", "📊 Results", "📚 Documentation"])

# Persistent workflow navigator: status is derived from the actual session state.
_workflow_loaded = bool(st.session_state.records)
_workflow_ready = bool(st.session_state.get("main_analysis_ready", False)) and _workflow_loaded
_workflow_comparative = _workflow_ready and len(st.session_state.records) >= 2
_workflow_steps = [
    ("01", "Load sequences", _workflow_loaded, not _workflow_loaded),
    ("02", "Run analysis", _workflow_ready, _workflow_loaded and not _workflow_ready),
    ("03", "Inspect results", _workflow_ready, False),
    ("04", "Compare sequences", _workflow_comparative, _workflow_ready and not _workflow_comparative),
]
_workflow_html = ["<nav class='workflow-nav' aria-label='Analysis workflow'>"]
for _number, _label, _done, _current in _workflow_steps:
    _state = "complete" if _done else ("current" if _current else "pending")
    _symbol = "✓" if _done else _number
    _workflow_html.append(
        f"<div class='workflow-step {_state}'><span class='workflow-step-number'>{_symbol}</span>"
        f"<span class='workflow-step-label'>{_label}</span></div>"
    )
_workflow_html.append("</nav>")
st.markdown("".join(_workflow_html), unsafe_allow_html=True)

# HOME
with tabs[0]:
    with st.container(key="dnaflexure-home-page"):
        page_head("A sequence-level framework for B-DNA mechanics", "home")
        app_dir = Path(__file__).resolve().parent
        image_candidates = (
            app_dir / "flexibility_modes.webp",
            app_dir / "flexibility_modes.png",
        )
        home_image = next((p for p in image_candidates if p.is_file()), None)

        # Landing-page introduction: scientific purpose first, visual framework alongside.
        intro_text, intro_visual = st.columns([1.12, 0.88], gap="large", vertical_alignment="center")
        with intro_text:
            st.markdown(
                "<div class='home-eyebrow'>COMPUTATIONAL DNA STRUCTURAL BIOLOGY</div>"
                "<div class='home-title'>Explore how DNA sequence encodes mechanical behaviour.</div>"
                "<p class='home-lede'>DNAflexure maps overlapping DNA k-mers to descriptor-specific measurements of "
                "bending, twisting and stretching. It supports position-resolved profiles, multi-sequence summaries "
                "and two-group comparisons while retaining the native scale and interpretation of each descriptor.</p>",
                unsafe_allow_html=True,
            )
            st.markdown(
                "<div class='home-principle'><span class='home-principle-label'>ANALYTICAL PRINCIPLE</span>"
                f"<p>{HOME_PRINCIPLE_TEXT}</p></div>",
                unsafe_allow_html=True,
            )
        with intro_visual:
            if home_image is not None:
                with st.container(border=True):
                    st.image(str(home_image), width="stretch")
                st.caption(HOME_IMAGE_CAPTION)
            else:
                st.warning("The Home illustration is missing. Restore flexibility_modes.webp to the application directory.")

        st.markdown(
            "<div class='home-section-heading'><span>01</span><div><h3>Three complementary deformation modes</h3>"
            "<p>Each mode is analysed independently using its available sequence-dependent descriptors.</p></div></div>",
            unsafe_allow_html=True,
        )
        mode_cols = st.columns(3, gap="medium")
        for col, (name, subtitle, detail) in zip(mode_cols, HOME_MODE_CONTENT):
            with col:
                st.markdown(
                    f"<div class='home-mode-card mode-{name.lower()}'>"
                    f"<div class='home-mode-kicker'>{name.upper()}</div>"
                    f"<div class='home-mode-title'>{subtitle}</div>"
                    f"<p>{detail}</p></div>",
                    unsafe_allow_html=True,
                )

        st.markdown(
            "<div class='home-section-heading'><span>02</span><div><h3>Analysis capabilities</h3>"
            "<p>From an individual sequence to comparative datasets.</p></div></div>",
            unsafe_allow_html=True,
        )
        feature_cols = st.columns(4, gap="medium")
        feature_icons = ("01", "02", "03", "04")
        for col, (title, desc), number in zip(feature_cols, HOME_FEATURES, feature_icons):
            with col:
                st.markdown(
                    f"<div class='home-feature-card'><span>{number}</span><b>{title}</b>"
                    f"<p>{desc}</p></div>",
                    unsafe_allow_html=True,
                )
        st.markdown(
            "<div class='home-footer-note'>"
            "<b>Scientific interpretation</b> · Descriptor provenance, units, statistical assumptions and limitations "
            "are documented alongside the analysis methods. Review the Documentation section before interpreting results."
            "</div>",
            unsafe_allow_html=True,
        )

# UPLOAD
with tabs[1]:
    with st.container(key="dnaflexure-upload-page"):
        page_head("Prepare DNA sequences for analysis", "upload")
        input_mode = st.radio(
            "Analysis input mode",
            ["Single sequence", "Multiple sequences", "Two datasets (A and B)"],
            horizontal=True, key="dnaflexure_input_mode",
            help="Choose the analysis design first. Two-dataset comparisons are configured in Advanced analysis below."
        )
        if input_mode == "Single sequence":
            st.caption("Load one DNA sequence for position-resolved bending, twisting and stretching profiles.")
        elif input_mode == "Multiple sequences":
            st.caption("Load a multi-FASTA collection for per-sequence profiles, sequence-level summaries and comparative visualisation.")
        else:
            st.caption("Prepare independent Dataset A and Dataset B in the Advanced analysis section on this page. Both groups are analysed using the same descriptor definitions.")
        st.markdown(f"<div class='section-card'><div class='section-title'>Choose how to provide the sequence data</div>Upload FASTA, paste FASTA or plain DNA, load an example, or retrieve a sequence from NCBI. Web uploads are intended for files up to {MAX_UPLOAD_MB} MB. For larger genomes, large batches or long-running analyses, use the standalone Jupyter notebook.</div>",unsafe_allow_html=True)
        method=st.radio("Input source",["Upload FASTA / text file","Paste sequence(s)","Example data","NCBI fetch"],horizontal=True,key="input_method")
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
            st.dataframe(df,width="stretch",hide_index=True)
            st.download_button("Download loaded sequences as FASTA", "\n".join(f">{n}\n{s}" for n,s in st.session_state.records),
                               file_name="DNAflexure_input.fasta",mime="text/plain")
            st.success("Input is ready.")
            run_col, help_col = st.columns([1, 2])
            with run_col:
                if st.button("▶  RUN ANALYSIS", type="primary", width="stretch", key="run_main_analysis"):
                    st.session_state["main_analysis_ready"] = True
                    st.session_state["comparative_publication_bundle"] = None
                    st.session_state["comparative_bundle_key"] = None
                    st.session_state["main_analysis_requested_at"] = len(st.session_state.records)
                    st.session_state.pop("results_publication_bundle", None)
                    st.session_state.pop("results_publication_bundle_desc", None)
                    st.toast("Analysis is ready. Open the Results tab.", icon="🧬")
            with help_col:
                st.caption("No keyboard shortcut is required. Load sequences, then use the Run Analysis button. Results are calculated when you open the Results tab.")
        else:
            st.info("No sequences loaded yet.")

# RESULTS
with tabs[2]:
    with st.container(key="dnaflexure-results-page"):
        page_head("Sequence profiles and statistical summaries","results")
        records=st.session_state.records
        if not records:
            st.info("Load one or more sequences in Upload & Analyse first.")
        elif not st.session_state.get("main_analysis_ready", False):
            st.info("Your sequences are loaded. Return to Upload & Analyse and select **RUN ANALYSIS** to prepare the Results workspace.")
        else:
            descriptors=available_descriptors(REGISTRY)
            selected=[]
            sequence_lengths=[len(seq) for _, seq in records]
            total_bp=sum(sequence_lengths)
            length_label=(f"{min(sequence_lengths):,}–{max(sequence_lengths):,} nt"
                          if len(set(sequence_lengths)) > 1 else f"{sequence_lengths[0]:,} nt")
            mode_count=sum(1 for mode in DEFORMATION_MODES
                           if any(key in descriptors for key in MODE_DESCRIPTORS.get(mode, [])))
            st.markdown(
                "<div class='results-intro'><div><div class='home-eyebrow'>ANALYSIS WORKSPACE</div>"
                "<h3>Sequence set overview</h3><p>Confirm the input dataset, then choose the descriptor profiles "
                "to inspect. Positional comparisons require equal-length, biologically aligned sequences.</p></div></div>",
                unsafe_allow_html=True,
            )
            overview_cols=st.columns(4, gap="medium")
            overview_items=(
                ("SEQUENCES", f"{len(records):,}", "Input records"),
                ("TOTAL LENGTH", f"{total_bp:,}", "Nucleotide positions"),
                ("LENGTH RANGE", length_label, "Per-sequence length"),
                ("DEFORMATION MODES", f"{mode_count}/3", "With available descriptors"),
            )
            for col, (label, value, note) in zip(overview_cols, overview_items):
                with col:
                    st.markdown(
                        f"<div class='results-stat'><div class='results-stat-label'>{label}</div>"
                        f"<div class='results-stat-value'>{value}</div><div class='results-stat-note'>{note}</div></div>",
                        unsafe_allow_html=True,
                    )
            st.markdown(
                "<div class='results-section-label'><span>01</span><b>Choose descriptor profiles</b></div>",
                unsafe_allow_html=True,
            )
            st.markdown("Select a deformation mode to quickly include its available descriptors, then refine the selection below. Native descriptor values and units are retained.")
            mode_cols=st.columns(3, gap="medium")
            for mode, col in zip(DEFORMATION_MODES, mode_cols):
                available=[k for k in MODE_DESCRIPTORS.get(mode, []) if k in descriptors]
                with col:
                    _mode_slug=mode.lower()
                    st.markdown(
                        f"<div class='mode-choice-card mode-{_mode_slug}'><span class='mode-choice-kicker'>DEFORMATION MODE</span>"
                        f"<b>{mode}</b><small>{len(available)} available descriptor(s)</small></div>",
                        unsafe_allow_html=True,
                    )
                    if st.button(f"Select all {mode}", key=f"select_all_{_mode_slug}",
                                 disabled=not available, width="stretch"):
                        st.session_state[f"mode_select_{_mode_slug}"] = available
            selection_cols=st.columns(3, gap="medium")
            for mode, col in zip(DEFORMATION_MODES, selection_cols):
                available=[k for k in MODE_DESCRIPTORS.get(mode, []) if k in descriptors]
                with col:
                    chosen=st.multiselect(f"{mode} descriptors", available,
                                          default=available,
                                          format_func=lambda key: REGISTRY[key]["display_name"],
                                          key=f"mode_select_{mode.lower()}")
                selected.extend(chosen)
            equal=len({len(s) for _,s in records})==1
            if not selected:
                st.warning("No descriptor selected; displaying all descriptors.")
                selected=descriptors
            selected=[d for d in selected if any(len(seq)>=int(REGISTRY[d]["k"]) for _,seq in records)]
            if not selected:
                st.warning("None of the available descriptors can be calculated for the current sequence lengths.")
            st.markdown(
                f"<div class='results-readiness'><span class='readiness-dot'></span>"
                f"<b>{'Equal-length sequences' if equal else 'Variable-length sequences'}</b>"
                f"<span>{len(records):,} record(s) loaded · {'Positional overlays are available when records are biologically aligned.' if equal else 'Position-wise overlays and positional inference are unavailable for unequal lengths.'}</span></div>",
                unsafe_allow_html=True,
            )
            seq_table=cached_sequence_level_table(tuple(records),tuple(selected))
            if seq_table.empty: st.warning("No sequence is long enough for the selected descriptors.")
            else:
                desc=st.selectbox("Descriptor for detailed visualization",selected)
                meta=REGISTRY[desc]
                unit=meta["units"]
                eligible_records=[(name,seq) for name,seq in records if len(seq)>=int(meta["k"])]
                excluded_records=[name for name,seq in records if len(seq)<int(meta["k"])]
                if excluded_records:
                    st.warning(f"{len(excluded_records)} sequence record(s) are shorter than this descriptor's {meta['k']}-mer size and are excluded from its profile and sequence-level summaries.")
                if not eligible_records:
                    st.warning("No input sequence is long enough for this descriptor.")
                    st.stop()
                # Descriptor profile: make the observation unit and display mode explicit.
                mode_color=PLOT_COLORS.get(str(meta.get("category", "")).lower(), COLOR_MEAN)
                equal_length=len({len(seq) for _,seq in eligible_records})==1
                profile_options=( ["Individual sequences", "Across-sequence mean ± SD", "Individual + mean ± SD"]
                                  if equal_length and len(eligible_records)>1 else ["Individual sequences"] )
                profile_mode=st.radio("Profile display",profile_options,horizontal=True,
                                      key=f"profile_display_{desc}")
                record_names=[name for name,_ in eligible_records]
                default_names=record_names if len(record_names)<=8 else record_names[:8]
                chosen_names=st.multiselect("Sequences shown in the profile",record_names,
                                            default=default_names,key=f"profile_records_{desc}")
                profile_fig=go.Figure()
                if profile_mode in ("Individual sequences", "Individual + mean ± SD"):
                    for i,(name,seq) in enumerate(eligible_records):
                        if name not in chosen_names: continue
                        pos,values=cached_profile_sequence(seq,desc)
                        profile_fig.add_trace(go.Scatter(x=pos,y=values,mode="lines",name=name,
                            line=dict(width=1.35),opacity=.68,connectgaps=False,
                            hovertemplate="Position: %{x:.1f} nt<br>Lookup value: %{y:.5g}<extra>%{fullData.name}</extra>"))
                if profile_mode in ("Across-sequence mean ± SD", "Individual + mean ± SD"):
                    matrix=np.vstack([cached_profile_sequence(seq,desc)[1] for _,seq in eligible_records])
                    n_valid=np.sum(np.isfinite(matrix),axis=0)
                    mean=np.divide(np.nansum(matrix,axis=0),n_valid,
                                   out=np.full(matrix.shape[1],np.nan),where=n_valid>0)
                    sd=np.nanstd(matrix,axis=0,ddof=1) if len(eligible_records)>1 else np.full(matrix.shape[1],np.nan)
                    x=cached_profile_sequence(eligible_records[0][1],desc)[0]
                    profile_fig.add_trace(go.Scatter(x=np.r_[x,x[::-1]],y=np.r_[mean+sd,(mean-sd)[::-1]],
                        fill="toself",fillcolor="rgba(8,126,131,.15)",line=dict(width=0),
                        name="Across-sequence ±1 SD",hoverinfo="skip"))
                    profile_fig.add_trace(go.Scatter(x=x,y=mean,mode="lines",name="Across-sequence mean",
                        line=dict(color=mode_color,width=2.8),connectgaps=False))
                profile_fig.update_layout(title=f"{meta['display_name']} · descriptor profile",
                    xaxis_title="Sequence position (nt; k-mer midpoint, 1-based)",
                    yaxis_title=unit,legend_title="Profile",height=470)
                show_plot(profile_fig,height=480)
                if len(eligible_records)>8 and profile_mode in ("Individual sequences", "Individual + mean ± SD"):
                    st.caption(f"Showing {len(chosen_names)} of {len(eligible_records)} eligible records in the individual traces. Across-sequence summaries and exported statistics use all eligible records.")
                if equal_length and len(eligible_records)>1:
                    st.caption("The mean ± SD profile is descriptive and assumes that records share a defensible positional alignment. No positional p-values are calculated for this single-cohort view.")
                else:
                    st.caption("Records of unequal length are displayed individually. An across-sequence positional mean is not calculated.")
                if desc == "loopseq_hexamer_cyclizability":
                    st.markdown("#### Loop-seq 6-mer cyclizability model")
                    c0_rows=[]
                    for name,seq in records:
                        try:
                            c0_value=cached_predict_loopseq_c0(seq)
                        except ValueError:
                            c0_value=np.nan
                        c0_rows.append({"Sequence":name,"Length_nt":len(seq),"Predicted Loop-seq C0":c0_value})
                    c0_df=pd.DataFrame(c0_rows)
                    st.dataframe(c0_df,width="stretch",hide_index=True)
                    st.caption("C0 is reported for unambiguous 50-nt variable inserts or 100-nt constructs with the exact training adapters; adapters are removed before scoring. For each insert, C0 = fitted intercept + sum of its 45 overlapping hexamer coefficients. The coefficient profile is a conditional regression contribution, not an independent physical measurement.")
                doi = meta.get("doi")
                doi_html = (f"<a href='https://doi.org/{doi}' target='_blank' rel='noopener'>{doi}</a>"
                            if doi else "Not supplied")
                provenance_class = "badge-verified" if str(meta.get("status", "")).lower() in ("verified", "primary-source-verified", "verified-primary") or str(meta.get("status", "")).lower().startswith("verified_") else "badge-caution"
                st.markdown(
                    "<div class='section-card'><div class='section-title'>Physical provenance &amp; interpretation</div>"
                    f"<b>Mode:</b> {meta.get('deformation_mode','Unassigned')} &nbsp; | &nbsp; "
                    f"<b>Units:</b> {meta.get('units','unspecified')}<br>"
                    f"<b>Direction convention:</b> {meta.get('direction_convention',meta.get('direction','Not specified'))}<br>"
                    f"<b>Source:</b> {meta.get('source_citation',meta.get('source','Not specified'))}<br>"
                    f"<b>DOI:</b> {doi_html}<br>"
                    f"<b>Provenance status:</b> <span class='{provenance_class}'>{meta.get('status','unverified')}</span><br>"
                    f"<b>Interpretation:</b> {meta.get('interpretation','Not specified')}<br>"
                    f"<b>Limitations:</b> {meta.get('limitations',meta.get('limitation','Not specified'))}</div>",
                    unsafe_allow_html=True)
                mode_col, stretch_col = st.columns(2, gap="large")
                with mode_col:
                    st.markdown("#### 3-Mode Comparative Profile")
                    representative = {}
                    for mode in DEFORMATION_MODES:
                        available=set(available_descriptors(REGISTRY))
                        candidates=[k for k in MODE_DESCRIPTORS.get(mode,[]) if k in available]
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
                        st.pyplot(fig3, width="stretch")
                        st.download_button("Download 3-mode figure (600 dpi PNG)",
                            data=fig_to_bytes(fig3,"png"),file_name="DNAflexure_3mode_profile.png",mime="image/png")
                        plt.close(fig3)
                with stretch_col:
                    st.markdown("#### Stretching Dual-Regime Comparison")
                    available=set(available_descriptors(REGISTRY))
                    stretch_keys=[k for k in MODE_DESCRIPTORS.get("Stretching",[]) if k in available]
                    if "axial_stiffness" in stretch_keys and "stacking_energy_kilchherr" in stretch_keys:
                        stretch_record=st.selectbox("Sequence for dual-regime plot",
                            range(len(records)),format_func=lambda i: records[i][0],key="stretch_record_index")
                        try:
                            figstretch=plot_stretching_dual_regime(records[stretch_record][1],REGISTRY)
                            st.pyplot(figstretch,width="stretch")
                            st.download_button("Download dual-regime figure (600 dpi PNG)",
                                data=fig_to_bytes(figstretch,"png"),file_name="DNAflexure_stretching_dual_regime.png",mime="image/png")
                            plt.close(figstretch)
                        except Exception as exc:
                            st.warning(f"Stretching comparison unavailable: {exc}")
                    else:
                        st.info("Both local axial stiffness and Kilchherr stacking-energy lookup tables are required for this view.")
                st.markdown("<div class='results-section-label'><span>02</span><b>Sequence-level distributions</b></div>",unsafe_allow_html=True)
                sub=seq_table[seq_table.Descriptor==desc].copy()
                means=sub["Mean"].to_numpy(dtype=float)
                finite_means=means[np.isfinite(means)]
                mean_col,median_col,records_col,coverage_col=st.columns(4,gap="medium")
                summary_values=(
                    (mean_col,"GRAND MEAN",f"{np.mean(finite_means):.4g}" if len(finite_means) else "—"),
                    (median_col,"MEDIAN",f"{np.median(finite_means):.4g}" if len(finite_means) else "—"),
                    (records_col,"RECORDS",f"{len(finite_means):,}"),
                    (coverage_col,"MEAN COVERAGE",f"{100*np.mean(sub.Resolved_kmers/(sub.Length_nt-meta['k']+1)):.1f}%" if not sub.empty else "—"),
                )
                for col,label,value in summary_values:
                    with col:
                        st.markdown(f"<div class='results-stat'><div class='results-stat-label'>{label}</div><div class='results-stat-value'>{value}</div><div class='results-stat-note'>{unit if label in ('GRAND MEAN','MEDIAN') else 'Selected descriptor'}</div></div>",unsafe_allow_html=True)
                # One point per sequence: the primary between-sequence descriptive distribution.
                seq_dist=go.Figure()
                if len(finite_means):
                    seq_values=sub.loc[np.isfinite(sub.Mean),"Mean"].to_numpy(dtype=float)
                    seq_labels=sub.loc[np.isfinite(sub.Mean),"Sequence"].astype(str).to_numpy()
                    q1,median,q3=np.quantile(seq_values,[.25,.5,.75])
                    seq_dist.add_shape(type="line",x0=q1,x1=q3,y0=0,y1=0,
                        line=dict(color=mode_color,width=8),opacity=.28)
                    seq_dist.add_shape(type="line",x0=median,x1=median,y0=-.22,y1=.22,
                        line=dict(color=COLOR_INK,width=2))
                    jitter=np.linspace(-.11,.11,len(seq_values)) if len(seq_values)>1 else np.array([0.0])
                    seq_dist.add_trace(go.Scatter(x=seq_values,y=jitter,mode="markers",name="Sequence records",
                        text=seq_labels,marker=dict(color=mode_color,size=10,line=dict(color="white",width=1)),
                        hovertemplate="Sequence: %{text}<br>Mean: %{x:.5g}<extra></extra>"))
                    seq_dist.update_yaxes(visible=False,range=[-.3,.3],zeroline=False)
                seq_dist.update_layout(title=f"Between-sequence distribution · {meta['display_name']}",
                    xaxis_title=f"Per-sequence mean ({unit})",height=340,showlegend=False)
                show_plot(seq_dist,height=410)
                st.caption("Each point is one FASTA record, summarized by its mean descriptor value. The thick segment marks the interquartile range and the vertical marker the median. This is the primary sequence-level distribution; individual overlapping k-mers are not treated as independent replicates.")
                with st.expander("Within-sequence k-mer lookup distributions (descriptive)"):
                    st.caption("These distributions describe the spread of resolved overlapping k-mer lookup values within each sequence. Adjacent k-mers share nucleotides and are spatially dependent; do not interpret the plotted values as independent replicates. Plotting is deterministically thinned above 2,500 values per sequence; the exported profile CSV retains all returned values.")
                    distribution_rows=[]
                    for name,seq in eligible_records:
                        _,raw_values=cached_profile_sequence(seq,desc)
                        raw_values=raw_values[np.isfinite(raw_values)]
                        if len(raw_values)>2500:
                            raw_values=raw_values[np.linspace(0,len(raw_values)-1,2500,dtype=int)]
                        distribution_rows.extend({"Sequence":name,"Lookup_value":float(v)} for v in raw_values)
                    dist_df=pd.DataFrame(distribution_rows)
                    if not dist_df.empty:
                        raw_fig=px.violin(dist_df,x="Sequence",y="Lookup_value",box=True,points=False,
                            title=f"Within-sequence k-mer distributions · {meta['display_name']}")
                        raw_fig.update_yaxes(title=unit)
                        show_plot(raw_fig,height=430)
                    else:
                        st.info("No resolved k-mer values are available for this descriptor.")
                st.markdown("<div class='results-section-label'><span>03</span><b>Sequence-level statistics and exports</b></div>",unsafe_allow_html=True)
                st.dataframe(sub,width="stretch",hide_index=True)
                csv=sub.to_csv(index=False).encode()
                st.download_button("Download selected-descriptor statistics (CSV)",csv,
                    file_name=f"DNAflexure_{desc}_sequence_statistics.csv",mime="text/csv")
                all_csv=seq_table.to_csv(index=False).encode()
                st.download_button("Download all selected-descriptor statistics (CSV)",all_csv,
                    file_name="DNAflexure_all_selected_sequence_statistics.csv",mime="text/csv")
                if st.button("Prepare publication-ready figure and data bundle",type="primary",key=f"prepare_results_bundle_{desc}"):
                    try:
                        with st.spinner("Preparing PDF, SVG, 600-dpi TIFF, PNG figures and underlying CSV data..."):
                            st.session_state["results_publication_bundle"] = results_publication_bundle(
                                eligible_records,desc,seq_table,REGISTRY)
                            st.session_state["results_publication_bundle_desc"] = desc
                    except Exception as export_error:
                        st.error(f"Could not prepare the publication bundle: {export_error}")
                if (st.session_state.get("results_publication_bundle") is not None and
                    st.session_state.get("results_publication_bundle_desc")==desc):
                    st.download_button("Download publication bundle (ZIP)",
                        st.session_state["results_publication_bundle"],
                        file_name=f"DNAflexure_{desc}_publication_bundle.zip",mime="application/zip")

# RESULTS · MULTI-SEQUENCE COMPARISON
with tabs[2]:
    with st.container(key="dnaflexure-results-comparative-page"):
        page_head("Multi-sequence comparative analysis", "comparative")
        records = st.session_state.records
        if len(records) < 2:
            st.info("Load at least two FASTA records in Upload & Analyse, then select RUN ANALYSIS to enable comparative analysis.")
        elif not st.session_state.get("main_analysis_ready", False):
            st.info("Return to Upload & Analyse and select RUN ANALYSIS to prepare the sequence set.")
        else:
            descriptors = available_descriptors(REGISTRY)
            defaults = descriptors
            chosen = st.multiselect("Descriptors included in comparative analysis", descriptors,
                default=defaults, format_func=lambda key: REGISTRY[key].get("display_name", key),
                key="comparative_descriptors")
            st.caption("Each row represents one FASTA record. Native descriptor means remain available in their original units; z scores are used only for relative-pattern heatmaps, clustering and PCA.")
            if not chosen:
                st.warning("Select at least one descriptor to continue.")
            else:
                try:
                    native, zscores, long_table = comparative_profile_matrix(records, chosen, REGISTRY)
                    _valid_rows = int(native.notna().all(axis=1).sum())
                    _valid_descriptors = int(zscores.shape[1])
                    _status_cols = st.columns(3, gap="small")
                    for _col, _label, _value, _note in zip(
                        _status_cols,
                        ("SEQUENCE RECORDS", "DESCRIPTORS", "COMPLETE PROFILES"),
                        (f"{len(native):,}", f"{_valid_descriptors:,}", f"{_valid_rows:,}"),
                        ("Input records", "Selected for comparison", "Available for multivariate analysis"),
                    ):
                        with _col:
                            st.markdown(f"<div class='dashboard-status-card'><span>{_label}</span><b>{_value}</b><small>{_note}</small></div>", unsafe_allow_html=True)
                    with st.expander("Sequence-level descriptor matrix and native values", expanded=False):
                        st.dataframe(native.rename(columns={d: REGISTRY[d].get("display_name", d) for d in native.columns}),
                                     use_container_width=True)
                        st.download_button("Download native sequence-level means (CSV)",
                            native.to_csv(index=True).encode("utf-8"),
                            file_name="DNAflexure_sequence_descriptor_native_means.csv", mime="text/csv")
                    st.markdown("### Coordinated Bending–Twisting–Stretching overview")
                    overview_fig = comparative_overview_figure(native, zscores, REGISTRY)
                    st.pyplot(overview_fig, use_container_width=True)
                    plt.close(overview_fig)
                    st.caption("Within each descriptor column, values are standardized across the submitted sequences. Colours indicate relative values within this dataset, not a common physical scale across modes.")
                    st.markdown("### Descriptor-wise heatmaps")
                    for mode_name in DEFORMATION_MODES:
                        mode_desc = [d for d in chosen if REGISTRY[d].get("deformation_mode") == mode_name]
                        if mode_desc:
                            with st.expander(f"{mode_name} — {len(mode_desc)} descriptor(s)", expanded=True):
                                heatmap_fig = comparative_heatmap_figure(native, zscores, mode_desc, REGISTRY, mode_name)
                                st.pyplot(heatmap_fig, use_container_width=True)
                                plt.close(heatmap_fig)
                    with st.expander("Hierarchical clustering · sequence similarity", expanded=True):
                        try:
                            cluster_fig, cluster_matrix, _ = comparative_cluster_figure(zscores, REGISTRY)
                            st.pyplot(cluster_fig, use_container_width=True)
                            plt.close(cluster_fig)
                            st.caption(f"Average-linkage hierarchical clustering using Euclidean distances on descriptor-wise z scores; {len(cluster_matrix)} complete sequence records and {cluster_matrix.shape[1]} variable descriptors retained. No missing-value imputation was performed.")
                        except ValueError as exc:
                            st.info(f"Clustering not available: {exc}")
                    with st.expander("Principal component analysis · multivariate structure", expanded=True):
                        try:
                            pca_fig, pca_matrix, scores, ratios, loadings = comparative_pca_figure(zscores, REGISTRY)
                            st.pyplot(pca_fig, use_container_width=True)
                            plt.close(pca_fig)
                            st.caption(f"PCA of centered, descriptor-wise z scores; complete cases only. PC1 explains {ratios[0]*100:.1f}% and PC2 explains {ratios[1]*100:.1f}% of variance in the retained matrix.")
                            pca_cols = st.columns(2)
                            with pca_cols[0]:
                                st.download_button("Download PCA scores (CSV)",
                                    pd.DataFrame(scores[:, :2], index=pca_matrix.index, columns=["PC1_score", "PC2_score"]).to_csv().encode("utf-8"),
                                    file_name="DNAflexure_PCA_scores.csv", mime="text/csv")
                            with pca_cols[1]:
                                st.download_button("Download PCA loadings (CSV)", loadings.to_csv().encode("utf-8"),
                                    file_name="DNAflexure_PCA_loadings.csv", mime="text/csv")
                        except ValueError as exc:
                            st.info(f"PCA not available: {exc}")
                    if st.button("Prepare comparative publication bundle", key="prepare_comparative_bundle"):
                        with st.spinner("Generating heatmaps, clustering, PCA, overview figures and data tables..."):
                            try:
                                st.session_state["comparative_publication_bundle"] = comparative_publication_bundle(records, chosen, REGISTRY)
                                st.session_state["comparative_bundle_key"] = tuple(chosen)
                            except Exception as exc:
                                st.error(f"Could not prepare comparative bundle: {exc}")
                    if (st.session_state.get("comparative_publication_bundle") is not None and
                        st.session_state.get("comparative_bundle_key") == tuple(chosen)):
                        st.download_button("Download comparative analysis bundle (ZIP)",
                            st.session_state["comparative_publication_bundle"],
                            file_name="DNAflexure_multi_sequence_comparative_analysis.zip", mime="application/zip")
                except Exception as exc:
                    st.error(f"Comparative analysis could not be completed: {exc}")

# UPLOAD & ANALYSE · ADVANCED OPTIONS
with tabs[1]:
    with st.container(key="dnaflexure-upload-advanced-page"):
        page_head("Advanced analysis", "upload")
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
                if st.button("Load selected sequence set",type="primary",width="stretch"):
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
                        level=pd.concat([cached_sequence_level_table(tuple(ra),(desc,)).assign(Group="A"),
                                         cached_sequence_level_table(tuple(rb),(desc,)).assign(Group="B")],ignore_index=True)
                        groups={n:"A" for n,_ in ra}; groups.update({n:"B" for n,_ in rb})
                        combined=[(f"A|{n}",s) for n,s in ra]+[(f"B|{n}",s) for n,s in rb]
                        group_map={f"A|{n}":"A" for n,_ in ra}; group_map.update({f"B|{n}":"B" for n,_ in rb})
                        literature_only=st.session_state.get("two_sample_literature_variants", False)
                        if literature_only or not independent_replicates:
                            level=pd.concat([cached_sequence_level_table(tuple(ra),(desc,)).assign(Group="A"),
                                             cached_sequence_level_table(tuple(rb),(desc,)).assign(Group="B")],ignore_index=True)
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
                        dist_fig=px.box(dist_level,x="Group",y="Mean",color="Group",points="all",
                            color_discrete_map={"A":COLOR_A,"B":COLOR_B},
                            hover_data=["Sequence","Length_nt"],
                            title=f"Between-group distribution of sequence means · {REGISTRY[d]['display_name']}")
                        dist_fig.update_yaxes(title=f"Per-sequence mean ({REGISTRY[d]['units']})")
                        dist_fig.update_xaxes(title="Comparison group")
                        show_plot(dist_fig,height=420)
                        st.caption("Each point is one sequence record and is the sampling unit for sequence-level group tests. Overlapping k-mer positions are not treated as independent replicates.")
                    st.dataframe(level,width="stretch",hide_index=True)
                    st.dataframe(tests,width="stretch",hide_index=True)
                    if len({len(s) for _,s in ra0+rb0})==1:
                        posdf,mat_a,mat_b=cached_positional_two_group(tuple(ra0),tuple(rb0),d)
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
                                    start=logo_range[0],end=logo_range[1]),width="stretch")
                            with logo_b:
                                st.pyplot(logo_figure([s for _,s in rb0],"Group B · nucleotide frequency",
                                    start=logo_range[0],end=logo_range[1]),width="stretch")
                            st.markdown("**Signed nucleotide-frequency difference**")
                            st.pyplot(logo_figure([], "Group B − Group A",
                                difference=difference_matrix([s for _,s in ra0],[s for _,s in rb0]),
                                start=logo_range[0],end=logo_range[1]),width="stretch")
                            plt.close("all")
                        except Exception as logo_error:
                            st.warning(f"Sequence logos could not be rendered: {logo_error}")

                        st.dataframe(posdf,width="stretch",hide_index=True)
                        st.download_button("Download position-wise statistics CSV",posdf.to_csv(index=False).encode(),
                            file_name="DNAflexure_positionwise_statistics.csv",mime="text/csv")
                        if not inference_suppressed and st.button("Prepare publication figure bundle",type="secondary"):
                            try:
                                with st.spinner("Generating vector and high-resolution figures for all descriptors..."):
                                    st.session_state["two_publication_bundle"]=comparison_publication_bundle(ra0,rb0,descriptors=[d])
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
                    if st.button("▶  RUN WINDOW ANALYSIS",type="primary",width="stretch"):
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
                    fill="toself",fillcolor=COLOR_BAND,line=dict(width=0),
                    hoverinfo="skip",name="Across-sequence ±1 SD",showlegend=True))
                fig.add_trace(go.Scatter(x=x,y=mu,mode="lines",name="Across-sequence mean",
                    line=dict(color=COLOR_MEAN,width=3.4),
                    customdata=np.c_[sd,summary.Sequence_count],
                    hovertemplate="Position: %{x:.1f} nt<br>Mean: %{y:.5g}<br>Across-sequence SD: %{customdata[0]:.4g}<br>Sequences: %{customdata[1]}<extra></extra>"))
                fig.update_layout(title=f"{REGISTRY[desc]['display_name']} · {window}-nt window, {step}-nt step",
                    xaxis_title="Window midpoint (nt)",yaxis_title=f"Mean window property ({REGISTRY[desc]['units']})")
                show_plot(fig,height=500)
                st.caption("The solid curve is the mean across sequences at each window position. The shaded band is ±1 SD across sequences; it is descriptive variation, not a confidence interval.")
                st.dataframe(summary,width="stretch",hide_index=True)
                with st.expander("View individual sequence-level window values"):
                    st.dataframe(win,width="stretch",hide_index=True)
                st.download_button("Download individual and summary window profiles (CSV)",win.to_csv(index=False).encode(),
                    file_name="DNAflexure_sliding_window_profiles.csv",mime="text/csv")
                st.download_button("Download across-sequence mean profile (CSV)",summary.to_csv(index=False).encode(),
                    file_name="DNAflexure_window_mean_profile.csv",mime="text/csv")

# RESULTS · SEQUENCE LOGOS
with tabs[2]:
    with st.container(key="dnaflexure-results-weblogo-page"):
        page_head("Sequence logo analysis", "results")
        st.markdown(
            "<p class='small-muted'>Visualise nucleotide conservation and positional sequence preferences "
            "from one aligned sequence collection, or compare two independent datasets with matched logos.</p>",
            unsafe_allow_html=True)
        st.markdown("### 01 · Input sequence datasets")
        col_a, col_b = st.columns(2, gap="large")
        with col_a:
            st.markdown("#### Dataset A")
            file_a = st.file_uploader("Upload FASTA or plain-text sequences", type=["fa","fasta","fna","txt"], key="weblogo_a")
            label_a = st.text_input("Dataset A label", "Dataset A", key="weblogo_label_a")
        with col_b:
            st.markdown("#### Dataset B · Optional")
            file_b = st.file_uploader("Upload second dataset for comparison", type=["fa","fasta","fna","txt"], key="weblogo_b")
            label_b = st.text_input("Dataset B label", "Dataset B", key="weblogo_label_b")
        st.caption("Accepted formats: FASTA (multi-record) or plain text with one sequence per line. Sequences must be aligned and equal in length.")
        with st.expander("Use the supplied Saccharomyces cerevisiae example datasets"):
            sample_dir=Path(__file__).resolve().parent/"datasets"/"weblogo_examples"
            sample_a=sample_dir/"s_cerevisiae_withoutmotif.txt"
            sample_b=sample_dir/"s_cerevisiae_withTATA.txt"
            if sample_a.exists() and sample_b.exists():
                st.write("Compact demonstration subset: 50 no-motif promoter sequences and 50 TATA-containing promoter sequences. Each record is 6,001 nt. The original full datasets are not bundled with the application.")
                st.download_button("Download no-motif example",sample_a.read_bytes(),file_name=sample_a.name,key="weblogo_sample_a")
                st.download_button("Download TATA example",sample_b.read_bytes(),file_name=sample_b.name,key="weblogo_sample_b")
            else:
                st.caption("Example files are not present in this installation.")
        st.markdown("### 02 · Logo settings")
        c1,c2,c3 = st.columns(3)
        with c1: region_start=st.number_input("Region start (1-based)",min_value=1,value=2951,step=1,key="weblogo_start")
        with c2: region_end=st.number_input("Region end (inclusive)",min_value=2,value=3011,step=1,key="weblogo_end")
        with c3: logo_type=st.selectbox("Logo representation",["Information content","Nucleotide frequency"],key="weblogo_type")
        correction=st.checkbox("Apply small-sample correction to information content",value=True,key="weblogo_correction")
        st.caption("The default 2951–3011 region reproduces the 60-nt region used in your supplied WebLogo notebook. Change it to suit other sequence sets.")
        if st.button("GENERATE SEQUENCE LOGOS",type="primary",key="weblogo_generate"):
            if not file_a:
                st.error("Upload Dataset A before generating a logo.")
            else:
                try:
                    from weblogo_analysis import parse_sequence_text, make_logo_figure, frequency_matrix, information_matrix
                    raw_a=file_a.getvalue().decode("utf-8-sig")
                    rec_a=parse_sequence_text(raw_a)
                    rec_b=parse_sequence_text(file_b.getvalue().decode("utf-8-sig")) if file_b else []
                    seq_a=[s for _,s in rec_a]; seq_b=[s for _,s in rec_b]
                    if not seq_a: raise ValueError("Dataset A contains no sequences.")
                    lengths_a={len(s) for s in seq_a}
                    if len(lengths_a)!=1: raise ValueError("Dataset A contains sequences of different lengths. Align them before logo generation.")
                    if seq_b and len({len(s) for s in seq_b})!=1: raise ValueError("Dataset B contains sequences of different lengths. Align them before logo generation.")
                    if seq_b and len(lengths_a|{len(s) for s in seq_b})!=1: raise ValueError("Datasets A and B must have the same sequence length to use a matched region.")
                    if region_end < region_start or region_end > len(seq_a[0]): raise ValueError(f"Selected region exceeds sequence length ({len(seq_a[0])} nt).")
                    st.session_state["weblogo_result"]={"a":seq_a,"b":seq_b,"la":label_a,"lb":label_b,"start":int(region_start),"end":int(region_end),"type":logo_type,"correction":correction}
                except Exception as exc: st.error(f"Could not prepare sequence logos: {exc}")
        result=st.session_state.get("weblogo_result")
        if result:
            try:
                from weblogo_analysis import make_logo_figure
                st.markdown("### 03 · Sequence logo visualisation")
                seq_a=result["a"]; seq_b=result["b"]
                ncols=2 if seq_b else 1
                logo_cols=st.columns(ncols,gap="large")
                fig_a,mat_a,cov_a=make_logo_figure(seq_a,result["la"],result["start"],result["end"],result["type"],small_sample_correction=result["correction"])
                with logo_cols[0]:
                    st.pyplot(fig_a,use_container_width=True)
                    st.download_button("Download Dataset A · PNG",fig_to_bytes(fig_a,"png",dpi=600),file_name="DNAflexure_WebLogo_Dataset_A.png",mime="image/png")
                    st.download_button("Download Dataset A · SVG",fig_to_bytes(fig_a,"svg"),file_name="DNAflexure_WebLogo_Dataset_A.svg",mime="image/svg+xml")
                plt.close(fig_a)
                if seq_b:
                    fig_b,mat_b,cov_b=make_logo_figure(seq_b,result["lb"],result["start"],result["end"],result["type"],small_sample_correction=result["correction"])
                    with logo_cols[1]:
                        st.pyplot(fig_b,use_container_width=True)
                        st.download_button("Download Dataset B · PNG",fig_to_bytes(fig_b,"png",dpi=600),file_name="DNAflexure_WebLogo_Dataset_B.png",mime="image/png")
                        st.download_button("Download Dataset B · SVG",fig_to_bytes(fig_b,"svg"),file_name="DNAflexure_WebLogo_Dataset_B.svg",mime="image/svg+xml")
                    plt.close(fig_b)
                    st.markdown("### 04 · Dataset comparison")
                    st.info("The two logos are calculated independently using the same positional region and representation. Compare their nucleotide composition and conservation position by position; differences are descriptive and are not a statistical test.")
                st.caption(f"Dataset A: {len(seq_a):,} sequences · Dataset B: {len(seq_b):,} sequences" if seq_b else f"Dataset A: {len(seq_a):,} sequences")
            except Exception as exc:
                st.error(f"Sequence-logo generation failed: {exc}")
        st.markdown("<div class='small-muted'>Method: per-position A/C/G/T frequencies. Information-content logos display nucleotide stack heights in bits (maximum 2 bits for DNA); ambiguous symbols are excluded from each position's denominator.</div>",unsafe_allow_html=True)

# DOCUMENTATION
with tabs[3]:
    with st.container(key="dnaflexure-docs-page"):
        page_head("Scientific documentation and descriptor provenance","docs")
        st.markdown("## 1. Scope and intended use")
        st.write("DNAflexure is a lookup-based sequence profiling platform for sequence-encoded B-DNA mechanical and curvature-associated descriptors. It maps every overlapping di- or trinucleotide to its supplied lookup value. It does not perform molecular dynamics, calculate an elastic tensor, reconstruct a complete 3D DNA trajectory, or produce a universal flexibility score.")
        st.markdown("## 2. Descriptor registry")
        doc=pd.DataFrame([{"Descriptor":n,"Description":m["display_name"],"k-mer":m["k"],"Units":m["units"],
            "Direction":m["direction"],"Evidence/provenance status":m["status"],"Source":m["source"],"DOI":m.get("doi","")} for n,m in REGISTRY.items()])
        st.dataframe(doc,width="stretch",hide_index=True)
        st.markdown("## 3. Complete lookup tables")
        st.caption("All values are the bundled lookup values; the software does not rescale them.")
        lookup=[]
        for n,m in REGISTRY.items():
            with st.expander(f"{n} · {m['display_name']} · {len(m['values'])} entries"):
                df=pd.DataFrame([{"k-mer":k,"Lookup value":v} for k,v in sorted(m["values"].items())])
                st.dataframe(df,width="stretch",hide_index=True)
                for k,v in sorted(m["values"].items()): lookup.append({"Descriptor":n,"k-mer":k,"Lookup value":v,"Units":m["units"]})
        lookup_df=pd.DataFrame(lookup)
        st.download_button(f"Download all {len(lookup_df):,} available lookup entries (CSV)",lookup_df.to_csv(index=False).encode(),
                           file_name="DNAflexure_all_lookup_tables.csv",mime="text/csv")
        st.markdown("## 4. Calculation and coordinate convention")
        st.latex(r"P_i=T_k(s_i s_{i+1}\ldots s_{i+k-1}),\quad i=1,\ldots,L-k+1")
        st.write("For a sequence of length L and k-mer order k, the profile contains L−k+1 overlapping lookup values. Coordinates are assigned to the midpoint of each k-mer (1-based). A dinucleotide profile has L−1 points; a trinucleotide profile has L−2 points. Ambiguous IUPAC-containing k-mers are missing (NaN), not zero. U is converted to T. No smoothing, interpolation or window averaging is applied to the default profile.")
        st.markdown("## 5. Statistical analysis")
        st.markdown("### Descriptive, multi-sequence analysis")
        st.write("For each sequence and descriptor, DNAflexure calculates the mean, SD, median, interquartile range, resolved k-mer count and missing count. The Results workspace shows individual profiles and, for equal-length records, an across-sequence mean ± SD profile when positional alignment is defensible. Its primary between-sequence distribution uses one mean per FASTA record. An optional within-sequence k-mer distribution is descriptive because adjacent overlapping k-mers are spatially dependent. The selected-descriptor publication bundle includes PDF, SVG, 600-dpi TIFF and PNG figures, profile-value CSV, sequence-statistics CSV and export notes.")
        st.markdown("### Multi-sequence comparative analysis")
        st.write("The Comparative Analysis workspace summarizes one sequence-level mean per FASTA record and descriptor. Descriptor-wise heatmaps standardize each descriptor column across the submitted sequence set; these z scores are relative to the current dataset and are not physical values or a composite flexibility score. Hierarchical clustering uses complete cases, Euclidean distance and average linkage. PCA uses complete cases and centered SVD on the descriptor-wise z-score matrix. No missing-value imputation is performed. Native sequence-level means and long-format statistics are exported separately. Sequence records are observational units and are not automatically independent biological replicates.")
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
        st.write(f"For each window [a,b], DNAflexure averages all resolved native k-mer values whose midpoint coordinates fall within that interval. Default window size is {DEFAULT_WINDOW_NT} nt and default step size is {DEFAULT_STEP_NT} nt. This is a user-selected summary of the native profile, not a physical property at a new molecular resolution. Window size and step must be reported with any result. All sequences must be equal length for direct overlays.")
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
