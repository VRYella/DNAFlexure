"""DNAflexure visual system: shared scientific palette, layout and editorial CSS."""
APP_TITLE="DNAflexure"; APP_ICON="🧬"; APP_LAYOUT="wide"; APP_INITIAL_SIDEBAR="collapsed"
PAGE_MAX_WIDTH="100%"; CARD_BORDER_WIDTH="1px"; CARD_RADIUS="14px"; PANEL_GAP="0.9rem"
PLOT_HEIGHT=470; PLOT_LINE_WIDTH=2.6
COLOR_INK="#172033"; COLOR_MUTED="#526174"; COLOR_GRID="#E2E8F0"
COLOR_A="#0284C7"; COLOR_B="#E84393"; COLOR_DIFFERENCE="#6C5CE7"
COLOR_MEAN="#00B5AD"; COLOR_BAND="rgba(0,181,173,0.16)"
MODE_COLORS={"Bending":"#0284C7","Twisting":"#6C5CE7","Stretching":"#E84393"}
BASE_COLORS={"A":"#168A45","C":"#2864B4","G":"#D69A16","T":"#C43D4B"}
DEFAULT_WINDOW_NT=10; DEFAULT_STEP_NT=1; SHOW_INDIVIDUAL_WINDOW_TRACES=False
CACHE_MAX_ENTRIES=64; MAX_UPLOAD_MB=5

# ---------------------------------------------------------------------------
# MASTER UI THEME — all visual tuning is intentionally centralised here.
# Edit these values to change typography, page colours, spacing and controls.
# ---------------------------------------------------------------------------
FONT_BODY = "DM Sans"
FONT_DISPLAY = "Manrope"
FONT_EDITORIAL = "Playfair Display"
FONT_MONO = "IBM Plex Mono"
FONT_BODY_SIZE = "16px"
FONT_LABEL_SIZE = "14px"
FONT_HELP_SIZE = "12px"
FONT_PAGE_TITLE_SIZE = "clamp(2.45rem, 4.2vw, 4.15rem)"
FONT_SECTION_TITLE_SIZE = "1.28rem"
PAGE_CANVASES = {
    "home": ("#F2EEFF", "#6552B8", "#30265F"),
    "upload": ("#EAF5FF", "#287DBB", "#173F66"),
    "results": ("#EAF7F0", "#238866", "#174C3B"),
    "comparative": ("#FFF1E7", "#C87343", "#713B25"),
    "advanced": ("#F0EFFF", "#6860C5", "#39336F"),
    "docs": ("#FFF8E8", "#AE812B", "#5E471C"),
}
UI_RADIUS = "18px"
UI_CARD_RADIUS = "15px"
UI_CONTROL_RADIUS = "12px"
UI_CONTENT_MAX_WIDTH = "1680px"
UI_PAGE_PADDING = "clamp(1.15rem, 3vw, 3.2rem)"
UI_MOTION_MS = "180ms"
UI_SHOW_STREAMLIT_CHROME = False
APP_CSS=r'''<style>
:root{
 --ink:#172b3a;--muted:#607382;--soft:#5f737f;--line:#dce5e9;--canvas:#f5f8f9;
 --surface:#ffffff;--surface-soft:#f8fbfb;--accent:#087e83;--accent-dark:#075e63;
 --accent-pale:#e8f4f3;--focus:#0b8f95;--shadow:0 8px 24px rgba(24,54,65,.055);
}
html,body,.stApp,button,input,textarea,select,[data-testid="stMarkdownContainer"]{font-family:'DM Sans',sans-serif!important;font-feature-settings:"kern" 1,"liga" 1}
.stApp,[data-testid="stAppViewContainer"],[data-testid="stMain"]{background:var(--canvas)!important;color:var(--ink)}
h1,h2,h3,h4,.brand,.page-head,.section-title{font-family:'Manrope',sans-serif!important;letter-spacing:-.025em!important;color:var(--ink)}
code,pre,textarea,[data-testid="stCode"]{font-family:'IBM Plex Mono',monospace!important}
p{line-height:1.65;color:#405564}.small-muted{color:var(--muted);font-size:.91rem;line-height:1.55}
.block-container{max-width:1440px!important;padding:1.5rem clamp(1rem,3vw,2.7rem) 3rem!important}
/* Persistent editorial masthead */
.hero{display:flex;align-items:center;gap:1.1rem;flex-wrap:wrap;padding:1rem 0 1.2rem;margin:0 0 1.15rem;border-bottom:1px solid var(--line);background:transparent;box-shadow:none;border-radius:0}
.hero:before{content:'DNA';display:flex;align-items:center;justify-content:center;width:46px;height:46px;border-radius:13px;background:var(--accent-pale);color:var(--accent-dark);font:800 13px 'Manrope',sans-serif;letter-spacing:.04em;border:1px solid #cce5e3}
.hero .brand{font-size:1.8rem;font-weight:800;color:var(--ink);line-height:1.1}
.hero .tag{display:block;max-width:760px;color:var(--muted);font-size:.96rem;font-weight:500;line-height:1.45}
/* Consistent, quiet navigation */
div[data-testid="stTabs"]{margin-top:.25rem}
div[data-testid="stTabs"] [role="tablist"]{display:flex;flex-wrap:wrap;gap:5px;padding:5px;background:#edf2f3;border:1px solid var(--line);border-radius:11px;box-shadow:none}
div[data-testid="stTabs"] [role="tab"]{border-radius:8px;padding:.62rem .95rem;color:#526674;font-weight:650;font-size:.91rem;border:1px solid transparent;transition:background .15s,color .15s}
div[data-testid="stTabs"] [role="tab"]:hover{color:var(--accent-dark);background:#fff}
div[data-testid="stTabs"] [role="tab"][aria-selected="true"]{background:#fff;color:var(--accent-dark);border-color:#d5e5e5;box-shadow:0 1px 3px rgba(23,43,58,.07)}
div[data-testid="stTabs"] [role="tab"]:focus-visible{outline:3px solid #77c5c4;outline-offset:2px}
/* Page titles share one typographic and colour system */
.page-head{display:flex;align-items:center;gap:.65rem;padding:1.05rem 0 .85rem;margin:.65rem 0 1rem;border-bottom:1px solid var(--line);font-size:1.35rem;font-weight:800;color:var(--ink);background:transparent;box-shadow:none;border-radius:0}
.page-head:before{content:'';width:4px;height:25px;border-radius:4px;background:var(--accent)}
.head-home,.head-upload,.head-results,.head-advanced,.head-docs{background:transparent;color:var(--ink)}
.section-card,.metric-card{background:var(--surface);border:1px solid var(--line);border-radius:12px;padding:1.05rem 1.15rem;margin:.45rem 0 .85rem;box-shadow:var(--shadow)}
.section-title{font-size:1.04rem;font-weight:800;color:var(--ink);margin-bottom:.45rem}
.mode-bending{border-left:3px solid #3989a8}.mode-twisting{border-left:3px solid #7772b8}.mode-stretching{border-left:3px solid #c47c83}
.metric-card{min-height:94px;padding:1rem 1.1rem}.metric-label{font-size:.8rem;color:var(--muted);font-weight:650;letter-spacing:.015em}.metric-value{font-size:1.65rem;color:var(--ink);font-weight:800;line-height:1.3;margin-top:.22rem}
.badge-verified,.badge-caution{display:inline-block;border-radius:6px;padding:.22rem .55rem;font-size:.76rem;font-weight:700}.badge-verified{background:#e8f4ee;color:#246447}.badge-caution{background:#fff4df;color:#805a19}
.stButton>button,.stDownloadButton>button{border:1px solid var(--accent);border-radius:8px;background:var(--accent);color:#fff;font-weight:700;min-height:2.55rem;padding:.55rem 1rem;box-shadow:none;transition:background .15s,border-color .15s,transform .15s}
.stButton>button:hover,.stDownloadButton>button:hover{background:var(--accent-dark);border-color:var(--accent-dark);color:#fff;transform:translateY(-1px);box-shadow:0 4px 10px rgba(8,126,131,.16)}
.stButton>button:focus-visible,.stDownloadButton>button:focus-visible{outline:3px solid #83cfcc;outline-offset:2px}
[data-testid="stTextArea"] textarea,[data-testid="stTextInput"] input,[data-testid="stNumberInput"] input,[data-testid="stSelectbox"] [data-baseweb="select"]>div{border:1px solid #cbd8de;border-radius:8px;background:#fff}
[data-testid="stTextArea"] textarea:focus,[data-testid="stTextInput"] input:focus{border-color:var(--focus);box-shadow:0 0 0 2px rgba(11,143,149,.12)}
[data-testid="stAlert"],[data-testid="stExpander"],[data-testid="stDataFrame"],[data-testid="stFileUploader"]{border-radius:10px}
[data-testid="stDataFrame"]{border:1px solid var(--line)}
hr{border-color:var(--line)!important}
footer{visibility:hidden}
/* Home landing page: editorial introduction and restrained scientific cards */
.home-eyebrow{font-size:.72rem;font-weight:800;letter-spacing:.12em;color:var(--accent-dark);margin:0 0 .65rem}
.home-title{font:800 clamp(1.75rem,3vw,2.55rem)/1.13 'Manrope',sans-serif;letter-spacing:-.045em;color:var(--ink);max-width:720px;margin:0 0 .85rem}
.home-lede{font-size:1.02rem;line-height:1.72;color:#435968;max-width:760px;margin:0 0 1.05rem}
.home-principle{border-left:3px solid var(--accent);background:#edf6f5;padding:.8rem 1rem;border-radius:0 9px 9px 0;margin:.7rem 0 0}
.home-principle-label{font-size:.68rem;font-weight:800;letter-spacing:.1em;color:var(--accent-dark)}
.home-principle p{font-size:.9rem;line-height:1.55;margin:.28rem 0 0;color:#435968}
.home-section-heading{display:flex;align-items:flex-start;gap:.8rem;margin:2rem 0 .85rem}
.home-section-heading>span,.results-section-label>span{display:inline-flex;align-items:center;justify-content:center;flex:0 0 28px;height:28px;border-radius:7px;background:var(--accent-pale);color:var(--accent-dark);font:800 .76rem 'IBM Plex Mono',monospace}
.home-section-heading h3{font:750 1.18rem/1.3 'Manrope',sans-serif;margin:0;color:var(--ink)}
.home-section-heading p{font-size:.88rem;color:var(--muted);margin:.2rem 0 0;line-height:1.45}
.home-mode-card{height:100%;min-height:172px;background:#fff;border:1px solid var(--line);border-top:3px solid var(--accent);border-radius:11px;padding:1rem 1.05rem;box-shadow:0 3px 12px rgba(24,54,65,.035)}
.home-mode-card.mode-bending{border-top-color:#3989a8}.home-mode-card.mode-twisting{border-top-color:#7772b8}.home-mode-card.mode-stretching{border-top-color:#c47c83}
.home-mode-kicker{font-size:.68rem;letter-spacing:.12em;font-weight:800;color:var(--muted);margin-bottom:.55rem}
.home-mode-title{font:750 1.02rem/1.35 'Manrope',sans-serif;color:var(--ink);margin-bottom:.42rem}
.home-mode-card p{font-size:.87rem;line-height:1.55;color:#526674;margin:0}
.home-feature-card{height:100%;min-height:130px;background:#fff;border:1px solid var(--line);border-radius:10px;padding:.9rem 1rem}
.home-feature-card>span{display:block;font:700 .7rem 'IBM Plex Mono',monospace;color:var(--accent);margin-bottom:.65rem}
.home-feature-card b{display:block;font-size:.91rem;color:var(--ink);margin-bottom:.25rem}
.home-feature-card p{font-size:.83rem;line-height:1.48;color:var(--muted);margin:0}
.home-footer-note{margin:1rem 0 .25rem;padding:.85rem 1rem;background:#eef3f4;border-radius:9px;color:#536875;font-size:.84rem;line-height:1.55}
.home-footer-note b{color:var(--ink)}
/* Results workspace: compact dataset context before analytical controls */
.results-intro{padding:.15rem 0 .5rem}
.results-intro h3{font:800 1.35rem 'Manrope',sans-serif;letter-spacing:-.025em;color:var(--ink);margin:0 0 .3rem}
.results-intro p{max-width:850px;font-size:.9rem;color:var(--muted);margin:0;line-height:1.55}
.results-stat{height:100%;min-height:105px;padding:.85rem 1rem;background:#fff;border:1px solid var(--line);border-radius:10px}
.results-stat-label{font-size:.67rem;font-weight:800;letter-spacing:.1em;color:var(--muted)}
.results-stat-value{font:800 clamp(1.2rem,2vw,1.65rem)/1.25 'Manrope',sans-serif;color:var(--ink);margin:.35rem 0 .18rem;overflow-wrap:anywhere}
.results-stat-note{font-size:.77rem;color:var(--soft)}
.results-section-label{display:flex;align-items:center;gap:.65rem;margin:1.55rem 0 .55rem}
.results-section-label b{font:750 1rem 'Manrope',sans-serif;color:var(--ink)}
.results-readiness{display:flex;align-items:center;gap:.5rem;flex-wrap:wrap;margin:.85rem 0 1rem;padding:.7rem .85rem;background:#edf6f5;border:1px solid #d6e9e7;border-radius:9px;font-size:.83rem;color:#48616b}
.results-readiness b{color:#174e50}.results-readiness span:last-child{color:#607782}
.readiness-dot{width:8px;height:8px;border-radius:50%;background:#16856f;display:inline-block}
@media(max-width:900px){.home-mode-card{min-height:0}.home-feature-card{min-height:0}.results-stat{min-height:94px}}
@media(max-width:760px){.home-title{font-size:1.75rem}.home-section-heading{margin-top:1.45rem}.results-stat-value{font-size:1.25rem}.results-readiness{align-items:flex-start}}
@media(max-width:760px){.block-container{padding:.65rem .8rem 1.5rem!important}.hero{gap:.75rem;padding:.65rem 0 1rem}.hero:before{width:39px;height:39px}.hero .brand{font-size:1.5rem}.hero .tag{font-size:.86rem;flex-basis:100%}div[data-testid="stTabs"] [role="tablist"]{gap:3px}div[data-testid="stTabs"] [role="tab"]{padding:.5rem .65rem;font-size:.82rem}.page-head{font-size:1.16rem}}
@media(prefers-reduced-motion:reduce){*,*:before,*:after{scroll-behavior:auto!important;transition:none!important;animation:none!important}}

/* ------------------------------------------------------------------
   DNAflexure page identities: each workflow has its own pale canvas.
   White analytical surfaces and native scientific plot colours remain
   consistent, so page colour never changes the meaning of data.
   ------------------------------------------------------------------ */
.st-key-dnaflexure-home-page{--page-bg:#f3f0ff;--page-accent:#7563c8;--page-ink:#342d60}
.st-key-dnaflexure-upload-page{--page-bg:#edf6ff;--page-accent:#3986c9;--page-ink:#244a70}
.st-key-dnaflexure-results-page{--page-bg:#edf8f3;--page-accent:#269b79;--page-ink:#245846}
.st-key-dnaflexure-comparative-page{--page-bg:#fff4ec;--page-accent:#d98250;--page-ink:#75452f}
.st-key-dnaflexure-advanced-page{--page-bg:#f2f1ff;--page-accent:#716bd0;--page-ink:#39366e}
.st-key-dnaflexure-docs-page{--page-bg:#fff9e9;--page-accent:#bd9139;--page-ink:#685126}
[class*="st-key-dnaflexure-"][class*="-page"]{
 background:radial-gradient(ellipse at 95% 0%,rgba(255,255,255,.78),transparent 34%),var(--page-bg)!important;
 border:1px solid rgba(65,83,105,.08);border-radius:20px;padding:1.05rem clamp(.8rem,2vw,1.55rem) 1.5rem;
 margin:.35rem 0 1rem;box-shadow:0 8px 28px rgba(32,52,72,.045);min-height:68vh;
}
[class*="st-key-dnaflexure-"][class*="-page"] .page-head{
 color:var(--page-ink)!important;border-bottom:1px solid rgba(65,83,105,.13);margin-top:.15rem;padding-top:.45rem;
}
[class*="st-key-dnaflexure-"][class*="-page"] .page-head:before{background:var(--page-accent);height:29px;width:5px}
[class*="st-key-dnaflexure-"][class*="-page"] .section-card,
[class*="st-key-dnaflexure-"][class*="-page"] .metric-card,
[class*="st-key-dnaflexure-"][class*="-page"] [data-testid="stDataFrame"]{
 border-color:rgba(65,83,105,.13);box-shadow:0 4px 15px rgba(32,52,72,.045)
}
/* Six softly tinted navigation tabs mirror their corresponding pages. */
div[data-testid="stTabs"] [role="tab"]:nth-child(1){background:#f0edff;color:#5e50a4}
div[data-testid="stTabs"] [role="tab"]:nth-child(2){background:#eaf4ff;color:#326d9f}
div[data-testid="stTabs"] [role="tab"]:nth-child(3){background:#eaf6ef;color:#287657}
div[data-testid="stTabs"] [role="tab"]:nth-child(4){background:#fff0e6;color:#a85e35}
div[data-testid="stTabs"] [role="tab"]:nth-child(5){background:#efeeff;color:#5954a8}
div[data-testid="stTabs"] [role="tab"]:nth-child(6){background:#fff7e4;color:#8b6b27}
div[data-testid="stTabs"] [role="tab"][aria-selected="true"]{filter:saturate(1.08);box-shadow:0 2px 7px rgba(30,45,60,.10);border-color:rgba(40,60,80,.14)}
/* Page-specific primary actions retain a shared shape but inherit identity. */
[class*="st-key-dnaflexure-"][class*="-page"] .stButton>button,
[class*="st-key-dnaflexure-"][class*="-page"] .stDownloadButton>button{background:var(--page-accent);border-color:var(--page-accent)}
[class*="st-key-dnaflexure-"][class*="-page"] .stButton>button:hover,
[class*="st-key-dnaflexure-"][class*="-page"] .stDownloadButton>button:hover{filter:brightness(.91)}
@media(max-width:760px){
 [class*="st-key-dnaflexure-"][class*="-page"]{border-radius:14px;padding:.65rem .7rem 1rem;min-height:0}
 div[data-testid="stTabs"] [role="tablist"]{overflow-x:auto;flex-wrap:nowrap;scrollbar-width:thin}
 div[data-testid="stTabs"] [role="tab"]{white-space:nowrap;flex:0 0 auto}
}
/* Workflow navigator: status is calculated from the current session, not decorative progress. */
.workflow-nav{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:.55rem;margin:.15rem 0 1.15rem;padding:.55rem;background:#f2f5f7;border:1px solid #e1e8ec;border-radius:13px}
.workflow-step{display:flex;align-items:center;gap:.58rem;min-width:0;padding:.62rem .72rem;border-radius:9px;background:#fff;border:1px solid #e5ebef;color:#7b8993;transition:transform .18s ease,box-shadow .18s ease,border-color .18s ease}
.workflow-step-number{display:inline-flex;align-items:center;justify-content:center;flex:0 0 27px;width:27px;height:27px;border-radius:50%;font:700 .7rem 'IBM Plex Mono',monospace;background:#edf1f4;color:#71808b}
.workflow-step-label{font-size:.82rem;font-weight:700;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
.workflow-step.complete{border-color:#cfe7db;background:#f7fcf9;color:#246448}
.workflow-step.complete .workflow-step-number{background:#dff2e7;color:#246448}
.workflow-step.current{border-color:#b8dedd;background:#f1fbfa;color:#075e63;box-shadow:0 2px 8px rgba(8,126,131,.07)}
.workflow-step.current .workflow-step-number{background:#d8efed;color:#075e63}
.workflow-step.pending{opacity:.78}
/* Interactive deformation-mode cards */
.mode-choice-card{display:flex;flex-direction:column;gap:.22rem;min-height:93px;padding:.85rem .95rem;margin:.15rem 0 .45rem;background:rgba(255,255,255,.88);border:1px solid #dfe7eb;border-top:3px solid #3989a8;border-radius:12px;box-shadow:0 3px 12px rgba(32,52,72,.035);transition:transform .18s ease,box-shadow .18s ease}
.mode-choice-card:hover{transform:translateY(-2px);box-shadow:0 8px 18px rgba(32,52,72,.09)}
.mode-choice-card.mode-bending{border-top-color:#3989a8}.mode-choice-card.mode-twisting{border-top-color:#7772b8}.mode-choice-card.mode-stretching{border-top-color:#c47c83}
.mode-choice-kicker{font:700 .63rem 'IBM Plex Mono',monospace;letter-spacing:.1em;color:#71808b}
.mode-choice-card b{font:800 1.08rem 'Manrope',sans-serif;color:#172b3a}
.mode-choice-card small{font-size:.77rem;color:#607382}
/* Compact, glanceable analysis-state indicators */
.dashboard-status-card{height:100%;min-height:88px;padding:.72rem .85rem;background:rgba(255,255,255,.88);border:1px solid #e0e7eb;border-radius:11px;box-shadow:0 3px 10px rgba(32,52,72,.035)}
.dashboard-status-card span{display:block;font:800 .62rem 'IBM Plex Mono',monospace;letter-spacing:.08em;color:#71808b}
.dashboard-status-card b{display:block;font:800 1.45rem 'Manrope',sans-serif;color:#172b3a;margin:.2rem 0}
.dashboard-status-card small{display:block;font-size:.73rem;color:#607382;line-height:1.35}
/* Expanders act as analytical panels, with a clear open/closed affordance. */
details[data-testid="stExpander"]{background:rgba(255,255,255,.82);border:1px solid rgba(65,83,105,.14);border-radius:12px;overflow:hidden;transition:border-color .16s ease,box-shadow .16s ease}
details[data-testid="stExpander"]:hover{border-color:rgba(8,126,131,.34);box-shadow:0 3px 12px rgba(32,52,72,.045)}
details[data-testid="stExpander"] summary{font-weight:700;color:#263d4b}
@media(max-width:760px){.workflow-nav{grid-template-columns:repeat(2,minmax(0,1fr));gap:.4rem}.workflow-step{padding:.52rem}.workflow-step-label{font-size:.74rem}.mode-choice-card{min-height:82px}.dashboard-status-card{min-height:78px}}
@media(prefers-reduced-motion:reduce){.workflow-step,.mode-choice-card,details[data-testid="stExpander"]{transition:none!important}.mode-choice-card:hover{transform:none}}


/* ------------------------------------------------------------------
   Form-control design system: visually clear, colourful controls that
   remain native Streamlit widgets and preserve keyboard accessibility.
   ------------------------------------------------------------------ */
:root{--control-radius:11px;--control-line:#d8e2e8;--control-shadow:0 2px 7px rgba(28,49,65,.045)}
/* Field labels and helper text */
div[data-testid="stWidgetLabel"] p{font-weight:700!important;color:#304858!important;font-size:.91rem!important;letter-spacing:-.005em}
div[data-testid="stCaptionContainer"] p{color:#6b7d89!important;font-size:.81rem!important;line-height:1.5}
/* Radio buttons: horizontal options become selectable pill tiles. */
div[data-testid="stRadio"] [role="radiogroup"]{display:flex;flex-wrap:wrap;gap:.48rem .55rem;align-items:stretch}
div[data-testid="stRadio"] label[data-baseweb="radio"]{position:relative;display:flex;align-items:center;gap:.48rem;margin:0!important;padding:.58rem .82rem!important;min-height:42px;background:rgba(255,255,255,.88);border:1px solid #d9e3e9;border-radius:10px;box-shadow:var(--control-shadow);transition:background .16s,border-color .16s,box-shadow .16s,transform .16s}
div[data-testid="stRadio"] label[data-baseweb="radio"]:hover{border-color:#9dbfc5;background:#fff;transform:translateY(-1px)}
div[data-testid="stRadio"] label[data-baseweb="radio"]:has(input:checked){background:#e8f4f3;border-color:#78b9b5;box-shadow:0 0 0 1px rgba(8,126,131,.08)}
div[data-testid="stRadio"] label[data-baseweb="radio"]:has(input:checked) p{color:#075e63!important;font-weight:750}
div[data-testid="stRadio"] label[data-baseweb="radio"]:focus-within{outline:3px solid rgba(8,126,131,.2);outline-offset:2px}
div[data-testid="stRadio"] [role="radiogroup"] p{font-size:.88rem;line-height:1.3;margin:0}
/* Checkbox controls: tidy selectable rows, including descriptor lists. */
div[data-testid="stCheckbox"]{padding:.12rem 0}
div[data-testid="stCheckbox"] label[data-testid="stCheckboxLabel"]{padding:.48rem .62rem;border:1px solid #e0e7ec;border-radius:9px;background:rgba(255,255,255,.76);transition:background .15s,border-color .15s}
div[data-testid="stCheckbox"] label[data-testid="stCheckboxLabel"]:hover{background:#fff;border-color:#a9c6cb}
div[data-testid="stCheckbox"] label:has(input:checked){background:#edf7f3;border-color:#b9ddcf}
div[data-testid="stCheckbox"] label p{font-size:.87rem;font-weight:550;color:#344b59}
/* Selectbox, multiselect and number/text inputs. */
div[data-testid="stSelectbox"] [data-baseweb="select"]>div,
div[data-testid="stMultiSelect"] [data-baseweb="select"]>div{min-height:43px!important;border:1px solid #d4e0e6!important;border-radius:10px!important;background:#fff!important;box-shadow:var(--control-shadow)!important;transition:border-color .15s,box-shadow .15s}
div[data-testid="stSelectbox"] [data-baseweb="select"]>div:hover,
div[data-testid="stMultiSelect"] [data-baseweb="select"]>div:hover{border-color:#91b9c0!important}
div[data-testid="stSelectbox"] [data-baseweb="select"]>div:focus-within,
div[data-testid="stMultiSelect"] [data-baseweb="select"]>div:focus-within{border-color:#168b8c!important;box-shadow:0 0 0 3px rgba(8,126,131,.11)!important}
div[data-testid="stMultiSelect"] [data-baseweb="tag"]{background:#e5f2f1!important;color:#075e63!important;border:1px solid #c9e3e0!important;border-radius:7px!important;font-weight:650}
div[data-testid="stTextInput"] input,div[data-testid="stNumberInput"] input,div[data-testid="stTextArea"] textarea{border:1px solid #d4e0e6!important;border-radius:10px!important;background:#fff!important;box-shadow:var(--control-shadow)!important}
/* Segmented controls and sliders. */
div[data-testid="stSegmentedControl"]{padding:4px;background:#eaf0f3;border:1px solid #dce5e9;border-radius:11px}
div[data-testid="stSegmentedControl"] button{border-radius:8px!important;font-weight:700!important;min-height:36px}
div[data-testid="stSegmentedControl"] button[aria-pressed="true"]{background:#fff!important;color:#075e63!important;box-shadow:0 1px 4px rgba(25,48,62,.12)!important}
div[data-testid="stSlider"] [data-baseweb="slider"] [role="slider"]{border:3px solid #fff;box-shadow:0 1px 5px rgba(20,50,60,.25)}
/* Buttons: primary actions are prominent; secondary actions are quiet. */
.stButton>button,.stDownloadButton>button{border-radius:10px!important;min-height:2.65rem!important;font-weight:750!important;letter-spacing:.005em;box-shadow:0 2px 5px rgba(18,65,73,.08)!important}
.stButton>button[kind="secondary"],.stDownloadButton>button[kind="secondary"]{background:#fff!important;color:#365363!important;border:1px solid #cfdde3!important;box-shadow:none!important}
.stButton>button[kind="secondary"]:hover,.stDownloadButton>button[kind="secondary"]:hover{background:#f1f7f7!important;border-color:#9dbfc5!important;color:#075e63!important}
.stButton>button:active,.stDownloadButton>button:active{transform:translateY(0) scale(.99)!important}
/* Upload area becomes a clear drop target with a soft tinted surface. */
div[data-testid="stFileUploader"] section{background:rgba(255,255,255,.78)!important;border:1.5px dashed #a9c3cc!important;border-radius:13px!important;padding:.8rem!important;transition:border-color .16s,background .16s}
div[data-testid="stFileUploader"] section:hover{border-color:#3986c9!important;background:#f8fcff!important}
div[data-testid="stFileUploader"] button{border-radius:8px!important}
/* Expanders and data tables form consistent analytical cards. */
details[data-testid="stExpander"]{background:rgba(255,255,255,.88)!important;border:1px solid #dce5e9!important;border-radius:12px!important;box-shadow:0 2px 8px rgba(25,50,65,.035)!important;margin:.35rem 0 .65rem!important}
details[data-testid="stExpander"] summary{padding:.72rem .9rem!important;font-weight:750!important;color:#2c4554!important}
details[data-testid="stExpander"] summary:hover{color:#087e83!important}
div[data-testid="stDataFrame"],div[data-testid="stTable"]{background:#fff;border:1px solid #dce5e9;border-radius:11px;overflow:hidden}
/* Alerts, progress and status feedback. */
div[data-testid="stAlert"]{border-radius:11px!important;border-width:1px!important;box-shadow:0 2px 8px rgba(25,50,65,.025)}
div[data-testid="stProgress"]>div>div{border-radius:20px}
/* Each page colours interactive selections with its own accent. */
[class*="st-key-dnaflexure-"][class*="-page"] div[data-testid="stRadio"] label:has(input:checked){background:color-mix(in srgb,var(--page-accent) 11%,white);border-color:color-mix(in srgb,var(--page-accent) 48%,white)}
[class*="st-key-dnaflexure-"][class*="-page"] div[data-testid="stRadio"] label:has(input:checked) p{color:var(--page-ink)!important}
[class*="st-key-dnaflexure-"][class*="-page"] div[data-testid="stCheckbox"] label:has(input:checked){background:color-mix(in srgb,var(--page-accent) 9%,white);border-color:color-mix(in srgb,var(--page-accent) 38%,white)}
/* Narrow screens: keep radio choices readable and prevent oversized controls. */
@media(max-width:760px){
 div[data-testid="stRadio"] [role="radiogroup"]{gap:.38rem}
 div[data-testid="stRadio"] label[data-baseweb="radio"]{padding:.48rem .62rem!important;min-height:39px}
 div[data-testid="stRadio"] [role="radiogroup"] p{font-size:.82rem}
 div[data-testid="stSegmentedControl"]{overflow-x:auto}
 .stButton>button,.stDownloadButton>button{width:100%}
}
@media(prefers-reduced-motion:reduce){div[data-testid="stRadio"] label[data-baseweb="radio"],div[data-testid="stFileUploader"] section,.stButton>button{transition:none!important;transform:none!important}}


/* ======================================================================
   DNAflexure editorial website shell — central theme overrides.
   All typography, page identities, dimensions and motion are controlled
   by the MASTER UI THEME values in ui_config.py.
   ====================================================================== */
@import url('https://fonts.googleapis.com/css2?family=DM+Sans:wght@400;500;600;700&family=IBM+Plex+Mono:wght@400;500;600&family=Manrope:wght@600;700;800&family=Playfair+Display:wght@600;700;800&display=swap');
:root{
 --ui-body: 'DM Sans', sans-serif;
 --ui-display: 'Manrope', sans-serif;
 --ui-editorial: 'Playfair Display', Georgia, serif;
 --ui-mono: 'IBM Plex Mono', monospace;
 --ui-body-size: 16px;
 --ui-page-title: clamp(2.45rem, 4.2vw, 4.15rem);
 --ui-section-title: 1.28rem;
 --ui-page-radius: 18px;
 --ui-card-radius: 15px;
 --ui-control-radius: 12px;
 --ui-motion: 180ms;
 --ui-home-bg:#F2EEFF;--ui-home-accent:#6552B8;--ui-home-ink:#30265F;
 --ui-upload-bg:#EAF5FF;--ui-upload-accent:#287DBB;--ui-upload-ink:#173F66;
 --ui-results-bg:#EAF7F0;--ui-results-accent:#238866;--ui-results-ink:#174C3B;
 --ui-comparative-bg:#FFF1E7;--ui-comparative-accent:#C87343;--ui-comparative-ink:#713B25;
 --ui-advanced-bg:#F0EFFF;--ui-advanced-accent:#6860C5;--ui-advanced-ink:#39336F;
 --ui-docs-bg:#FFF8E8;--ui-docs-accent:#AE812B;--ui-docs-ink:#5E471C;
}
/* Remove visible framework chrome; retain Streamlit's accessible widget behaviour. */
[data-testid="stHeader"], [data-testid="stToolbar"], [data-testid="stDecoration"],
[data-testid="stStatusWidget"], #MainMenu, footer{display:none!important;visibility:hidden!important;height:0!important}
[data-testid="stAppViewContainer"],.stApp,[data-testid="stMain"]{background:#F6F8FB!important}
[data-testid="stMainBlockContainer"],.block-container{max-width:var(--ui-content-max,1680px)!important;width:100%!important;padding:1.1rem var(--ui-page-padding,clamp(1.15rem,3vw,3.2rem)) 3.5rem!important}
html,body,.stApp,button,input,textarea,select,[data-testid="stMarkdownContainer"]{font-family:var(--ui-body)!important;font-size:var(--ui-body-size,16px)}
/* Brand masthead becomes a compact, full-width website header. */
.hero{position:relative;display:flex;align-items:center;gap:1.1rem;padding:1.15rem var(--ui-page-padding,clamp(1.15rem,3vw,3.2rem));margin:0!important;background:linear-gradient(105deg,#142D3B 0%,#1D4652 58%,#23636A 100%);border:0!important;border-radius:0!important;box-shadow:0 5px 24px rgba(19,45,59,.13)}
.hero:before{content:'DNA';width:52px;height:52px;flex:0 0 52px;border-radius:16px;background:linear-gradient(145deg,#DDF7F0,#BCE8DF);color:#155B5A;border:1px solid rgba(255,255,255,.55);font:800 14px var(--ui-display)}
.hero .brand{font:800 2rem/1.05 var(--ui-display)!important;letter-spacing:-.055em!important;color:#fff!important}
.hero .tag{font:500 .9rem/1.45 var(--ui-body)!important;color:#D6E8EA!important;max-width:820px}
/* Navigation resembles a website section switcher, not default tabs. */
div[data-testid="stTabs"]{margin:0 0 1.1rem!important;padding:.7rem var(--ui-page-padding,clamp(1.15rem,3vw,3.2rem))!important;background:#fff;border-bottom:1px solid #E5EAF0;box-shadow:0 3px 12px rgba(24,42,61,.035)}
div[data-testid="stTabs"] [role="tablist"]{display:flex;gap:.45rem;padding:0!important;background:transparent!important;border:0!important;border-radius:0!important;box-shadow:none!important;overflow-x:auto;scrollbar-width:thin}
div[data-testid="stTabs"] [role="tab"]{position:relative;flex:0 0 auto;border:1px solid transparent!important;border-radius:11px!important;padding:.72rem 1.02rem!important;background:transparent!important;color:#526477!important;font:700 .88rem var(--ui-body)!important;transition:background var(--ui-motion),color var(--ui-motion),transform var(--ui-motion)}
div[data-testid="stTabs"] [role="tab"]:hover{background:#F1F5F8!important;color:#183D4B!important;transform:translateY(-1px)}
div[data-testid="stTabs"] [role="tab"][aria-selected="true"]{background:#EAF4F3!important;color:#075E63!important;border-color:#D3E8E5!important;box-shadow:0 2px 7px rgba(25,66,71,.07)!important}
div[data-testid="stTabs"] [role="tab"]:after{display:none!important}
div[data-testid="stTabs"] [role="tabpanel"]{padding:0!important}
/* Every page is a full visual canvas with its own palette and typography. */
.st-key-dnaflexure-home-page{--page-bg:var(--ui-home-bg);--page-accent:var(--ui-home-accent);--page-ink:var(--ui-home-ink);--page-font:var(--ui-editorial)}
.st-key-dnaflexure-upload-page{--page-bg:var(--ui-upload-bg);--page-accent:var(--ui-upload-accent);--page-ink:var(--ui-upload-ink);--page-font:var(--ui-display)}
.st-key-dnaflexure-results-page{--page-bg:var(--ui-results-bg);--page-accent:var(--ui-results-accent);--page-ink:var(--ui-results-ink);--page-font:var(--ui-editorial)}
.st-key-dnaflexure-comparative-page{--page-bg:var(--ui-comparative-bg);--page-accent:var(--ui-comparative-accent);--page-ink:var(--ui-comparative-ink);--page-font:var(--ui-display)}
.st-key-dnaflexure-advanced-page{--page-bg:var(--ui-advanced-bg);--page-accent:var(--ui-advanced-accent);--page-ink:var(--ui-advanced-ink);--page-font:var(--ui-editorial)}
.st-key-dnaflexure-docs-page{--page-bg:var(--ui-docs-bg);--page-accent:var(--ui-docs-accent);--page-ink:var(--ui-docs-ink);--page-font:var(--ui-display)}
[class*="st-key-dnaflexure-"][class*="-page"]{position:relative;isolation:isolate;width:100%;min-height:76vh;margin:.3rem 0 1.5rem!important;padding:clamp(1.2rem,2.4vw,2.5rem)!important;border:1px solid rgba(40,55,75,.075)!important;border-radius:var(--ui-page-radius)!important;background:radial-gradient(ellipse at 92% 0%,rgba(255,255,255,.82),transparent 34%),linear-gradient(145deg,rgba(255,255,255,.18),transparent 48%),var(--page-bg)!important;box-shadow:0 14px 42px rgba(30,48,68,.065)!important}
/* Distinctive, oversized page names. */
.page-head{display:block!important;position:relative;margin:.2rem 0 1.55rem!important;padding:.35rem 0 1.05rem!important;border:0!important;border-bottom:1px solid color-mix(in srgb,var(--page-accent) 23%,transparent)!important;background:transparent!important;color:var(--page-ink)!important;font:800 var(--ui-page-title) / 1.04 var(--page-font,var(--ui-display))!important;letter-spacing:-.055em!important;max-width:1250px}
.page-head:before{content:'';display:block;width:66px;height:6px;margin:0 0 1rem;border-radius:8px;background:var(--page-accent)!important}
.head-home{font-family:var(--ui-editorial)!important}.head-upload{font-family:var(--ui-display)!important;font-weight:800!important}.head-results{font-family:var(--ui-editorial)!important}.head-comparative{font-family:var(--ui-display)!important;letter-spacing:-.065em!important}.head-advanced{font-family:var(--ui-editorial)!important}.head-docs{font-family:var(--ui-display)!important;letter-spacing:-.04em!important}
/* Cards and content blocks become a consistent modern website system. */
.section-card,.metric-card,.results-stat,.home-feature-card,.home-mode-card,.dashboard-status-card{border:1px solid rgba(49,67,85,.105)!important;border-radius:var(--ui-card-radius)!important;background:rgba(255,255,255,.88)!important;box-shadow:0 7px 22px rgba(31,51,70,.045)!important;backdrop-filter:blur(7px)}
.section-card{padding:1.25rem 1.4rem!important}.section-title{font:800 var(--ui-section-title) var(--ui-display)!important;letter-spacing:-.025em!important}
/* Controls: large, coherent, high-contrast and page-accent aware. */
div[data-testid="stWidgetLabel"] p{font:700 14px/1.45 var(--ui-body)!important;color:#273E50!important}
div[data-testid="stCaptionContainer"] p{font:500 12px/1.55 var(--ui-body)!important;color:#687A89!important}
div[data-testid="stRadio"] [role="radiogroup"]{gap:.55rem!important}
div[data-testid="stRadio"] label[data-baseweb="radio"]{min-height:48px!important;padding:.68rem 1rem!important;border:1px solid #D6E0E8!important;border-radius:var(--ui-control-radius)!important;background:rgba(255,255,255,.9)!important;box-shadow:0 2px 8px rgba(28,49,65,.035)!important;transition:all var(--ui-motion)!important}
div[data-testid="stRadio"] label[data-baseweb="radio"]:hover{border-color:var(--page-accent,#238866)!important;background:#fff!important;transform:translateY(-1px)}
div[data-testid="stRadio"] label[data-baseweb="radio"]:has(input:checked){border-color:var(--page-accent,#238866)!important;background:color-mix(in srgb,var(--page-accent,#238866) 10%,white)!important;box-shadow:0 0 0 1px color-mix(in srgb,var(--page-accent,#238866) 12%,transparent)!important}
div[data-testid="stCheckbox"] label{padding:.28rem .1rem;border-radius:8px}
div[data-testid="stCheckbox"] label:hover{background:rgba(255,255,255,.55)}
[data-testid="stSelectbox"] [data-baseweb="select"]>div,[data-testid="stMultiSelect"] [data-baseweb="select"]>div,[data-testid="stTextInput"] input,[data-testid="stTextArea"] textarea,[data-testid="stNumberInput"] input{min-height:46px!important;border:1px solid #D3DEE7!important;border-radius:var(--ui-control-radius)!important;background:rgba(255,255,255,.96)!important;box-shadow:0 2px 7px rgba(28,49,65,.025)!important}
[data-testid="stSelectbox"] [data-baseweb="select"]>div:focus-within,[data-testid="stMultiSelect"] [data-baseweb="select"]>div:focus-within,[data-testid="stTextInput"] input:focus,[data-testid="stTextArea"] textarea:focus{border-color:var(--page-accent,#238866)!important;box-shadow:0 0 0 3px color-mix(in srgb,var(--page-accent,#238866) 13%,transparent)!important}
[data-testid="stMultiSelect"] [data-baseweb="tag"]{border-radius:8px!important;background:color-mix(in srgb,var(--page-accent,#238866) 13%,white)!important;color:var(--page-ink,#174C3B)!important}
.stButton>button,.stDownloadButton>button{min-height:47px!important;border-radius:var(--ui-control-radius)!important;padding:.7rem 1.2rem!important;font:700 .9rem var(--ui-body)!important;letter-spacing:.005em;box-shadow:0 4px 12px color-mix(in srgb,var(--page-accent,#238866) 15%,transparent)!important;transition:all var(--ui-motion)!important}
.stButton>button:hover,.stDownloadButton>button:hover{transform:translateY(-2px)!important;filter:brightness(.94);box-shadow:0 8px 18px color-mix(in srgb,var(--page-accent,#238866) 22%,transparent)!important}
.stButton>button:focus-visible,.stDownloadButton>button:focus-visible{outline:3px solid color-mix(in srgb,var(--page-accent,#238866) 45%,white)!important;outline-offset:3px!important}
[data-testid="stSlider"] [data-baseweb="slider"] [role="slider"]{border-color:var(--page-accent,#238866)!important;box-shadow:0 0 0 4px color-mix(in srgb,var(--page-accent,#238866) 13%,transparent)!important}
[data-testid="stFileUploader"] section{border:2px dashed color-mix(in srgb,var(--page-accent,#238866) 42%,#D9E2EA)!important;border-radius:16px!important;background:rgba(255,255,255,.68)!important;padding:1.35rem!important;transition:all var(--ui-motion)!important}
[data-testid="stFileUploader"] section:hover{border-color:var(--page-accent,#238866)!important;background:rgba(255,255,255,.92)!important}
/* Expanders and tables read as content panels, not framework widgets. */
details[data-testid="stExpander"]{border:1px solid rgba(47,67,85,.13)!important;border-radius:14px!important;background:rgba(255,255,255,.82)!important;overflow:hidden;box-shadow:0 4px 14px rgba(31,51,70,.035)!important}
details[data-testid="stExpander"] summary{padding:.9rem 1rem!important;font:700 .93rem var(--ui-body)!important;color:var(--page-ink,#263D4B)!important}
details[data-testid="stExpander"] summary:hover{background:rgba(255,255,255,.72)!important}
[data-testid="stDataFrame"]{border:1px solid rgba(47,67,85,.14)!important;border-radius:13px!important;overflow:hidden!important;background:#fff!important}
[data-testid="stAlert"]{border-radius:13px!important;border:1px solid rgba(47,67,85,.1)!important}
/* Workflow ribbon is visually integrated into the site. */
.workflow-nav{background:rgba(255,255,255,.58)!important;border:1px solid #E4EAF0!important;border-radius:15px!important;padding:.55rem!important}
.workflow-step{border-radius:11px!important;min-height:49px;box-shadow:0 2px 7px rgba(31,51,70,.025)}
/* Responsive typography and page padding. */
@media(max-width:900px){:root{--ui-page-title:clamp(2rem,6vw,3.2rem)}[class*="st-key-dnaflexure-"][class*="-page"]{min-height:0!important;padding:1.15rem!important}}
@media(max-width:650px){.hero{padding:1rem 1.1rem!important}.hero .brand{font-size:1.65rem!important}.hero .tag{font-size:.78rem!important}div[data-testid="stTabs"]{padding:.5rem .65rem!important}div[data-testid="stTabs"] [role="tab"]{padding:.6rem .75rem!important;font-size:.8rem!important}.page-head{font-size:clamp(2rem,10vw,2.8rem)!important;margin-bottom:1rem!important}[class*="st-key-dnaflexure-"][class*="-page"]{border-radius:14px!important;padding:.85rem!important}}
@media(prefers-reduced-motion:reduce){*,*:before,*:after{transition:none!important;animation:none!important;scroll-behavior:auto!important}}

</style>'''

# Resolve all theme tokens from the values above. This keeps the visual system
# editable from one file instead of scattering CSS overrides through app.py.
_THEME_REPLACEMENTS = {
    "--ui-body: 'DM Sans', sans-serif;": f"--ui-body: '{FONT_BODY}', sans-serif;",
    "--ui-display: 'Manrope', sans-serif;": f"--ui-display: '{FONT_DISPLAY}', sans-serif;",
    "--ui-editorial: 'Playfair Display', Georgia, serif;": f"--ui-editorial: '{FONT_EDITORIAL}', Georgia, serif;",
    "--ui-mono: 'IBM Plex Mono', monospace;": f"--ui-mono: '{FONT_MONO}', monospace;",
    "--ui-body-size: 16px;": f"--ui-body-size: {FONT_BODY_SIZE};",
    "--ui-page-title: clamp(2.45rem, 4.2vw, 4.15rem);": f"--ui-page-title: {FONT_PAGE_TITLE_SIZE};",
    "--ui-section-title: 1.28rem;": f"--ui-section-title: {FONT_SECTION_TITLE_SIZE};",
    "--ui-page-radius: 18px;": f"--ui-page-radius: {UI_RADIUS};",
    "--ui-card-radius: 15px;": f"--ui-card-radius: {UI_CARD_RADIUS};",
    "--ui-control-radius: 12px;": f"--ui-control-radius: {UI_CONTROL_RADIUS};",
    "--ui-motion: 180ms;": f"--ui-motion: {UI_MOTION_MS};",
    "--ui-home-bg:#F2EEFF;": f"--ui-home-bg:{PAGE_CANVASES['home'][0]};",
    "--ui-home-accent:#6552B8;": f"--ui-home-accent:{PAGE_CANVASES['home'][1]};",
    "--ui-home-ink:#30265F;": f"--ui-home-ink:{PAGE_CANVASES['home'][2]};",
    "--ui-upload-bg:#EAF5FF;": f"--ui-upload-bg:{PAGE_CANVASES['upload'][0]};",
    "--ui-upload-accent:#287DBB;": f"--ui-upload-accent:{PAGE_CANVASES['upload'][1]};",
    "--ui-upload-ink:#173F66;": f"--ui-upload-ink:{PAGE_CANVASES['upload'][2]};",
    "--ui-results-bg:#EAF7F0;": f"--ui-results-bg:{PAGE_CANVASES['results'][0]};",
    "--ui-results-accent:#238866;": f"--ui-results-accent:{PAGE_CANVASES['results'][1]};",
    "--ui-results-ink:#174C3B;": f"--ui-results-ink:{PAGE_CANVASES['results'][2]};",
    "--ui-comparative-bg:#FFF1E7;": f"--ui-comparative-bg:{PAGE_CANVASES['comparative'][0]};",
    "--ui-comparative-accent:#C87343;": f"--ui-comparative-accent:{PAGE_CANVASES['comparative'][1]};",
    "--ui-comparative-ink:#713B25;": f"--ui-comparative-ink:{PAGE_CANVASES['comparative'][2]};",
    "--ui-advanced-bg:#F0EFFF;": f"--ui-advanced-bg:{PAGE_CANVASES['advanced'][0]};",
    "--ui-advanced-accent:#6860C5;": f"--ui-advanced-accent:{PAGE_CANVASES['advanced'][1]};",
    "--ui-advanced-ink:#39336F;": f"--ui-advanced-ink:{PAGE_CANVASES['advanced'][2]};",
    "--ui-docs-bg:#FFF8E8;": f"--ui-docs-bg:{PAGE_CANVASES['docs'][0]};",
    "--ui-docs-accent:#AE812B;": f"--ui-docs-accent:{PAGE_CANVASES['docs'][1]};",
    "--ui-docs-ink:#5E471C;": f"--ui-docs-ink:{PAGE_CANVASES['docs'][2]};",
}
for _old, _new in _THEME_REPLACEMENTS.items():
    APP_CSS = APP_CSS.replace(_old, _new)
APP_CSS = APP_CSS.replace("--ui-page-radius: 18px;", f"--ui-page-radius: {UI_RADIUS};")
APP_CSS = APP_CSS.replace("--ui-content-max,1680px", f"--ui-content-max,{UI_CONTENT_MAX_WIDTH}")
APP_CSS = APP_CSS.replace("--ui-page-padding,clamp(1.15rem,3vw,3.2rem)", f"--ui-page-padding,{UI_PAGE_PADDING}")

DEFORMATION_MODE_ORDER=("Bending","Twisting","Stretching")
SHOW_PHYSICAL_PROVENANCE=True


# ---------------------------------------------------------------------------
# Central application configuration: edit this file to tune the interface.
# ---------------------------------------------------------------------------
HOME_MODE_CONTENT = (
    ("Bending", "Curvature response",
     "Sequence-dependent bendability is described using empirical cyclizability, wedge-angle descriptors and persistence-length data."),
    ("Twisting", "Torsional response",
     "Helical twist and local twist variability describe rotational geometry; they are not interpreted as torsional stiffness."),
    ("Stretching", "Extension response",
     "Stretch-associated descriptors, including local axial stiffness, helical rise and stacking free energy, remain on their native scales."),
)
HOME_PRINCIPLE_TEXT = (
    "DNAflexure maps overlapping sequence k-mers to descriptor-specific values. "
    "Each descriptor remains on its native physical or empirical scale; bending, "
    "twisting and stretching measurements are not collapsed into a composite score."
)
HOME_IMAGE_CAPTION = (
    "Conceptual illustration of bending, torsional and stretching flexibility. "
    "The three modes are analysed as distinct physical observables."
)
HOME_FEATURES = (
    ("Single sequence", "Position-resolved descriptor profiles."),
    ("Multi-FASTA", "Sequence overlays and distribution summaries."),
    ("Two-group comparison", "Effect sizes, confidence intervals and statistical tests."),
    ("Sliding-window analysis", "Window-averaged profiles for long sequences."),
)
