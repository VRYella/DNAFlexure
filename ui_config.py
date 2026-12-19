"""DNAflexure UI design tokens and appearance controls.

Edit this file to tune the application without changing analysis code.
All dimensions are CSS values; colours use hex or rgba notation.
"""

# ── Brand and page metadata ───────────────────────────────────────────────
APP_TITLE = "DNAflexure"
APP_ICON = "🧬"
APP_LAYOUT = "wide"
APP_INITIAL_SIDEBAR = "collapsed"

# ── Layout and component dimensions ───────────────────────────────────────
PAGE_MAX_WIDTH = "100%"       # Keep the scientific workspace full-width.
CARD_BORDER_WIDTH = "2px"     # Strong card boundaries for visual grouping.
CARD_RADIUS = "14px"          # Rounded but restrained panel corners.
PANEL_GAP = "0.9rem"          # Space between scientific panels.
PLOT_HEIGHT = 470             # Default interactive plot height in pixels.
PLOT_LINE_WIDTH = 2.8         # Default trace thickness for readability.

# ── Light scientific palette ───────────────────────────────────────────────
COLOR_INK = "#172033"
COLOR_MUTED = "#526174"
COLOR_BORDER = "#C2CEDE"
COLOR_SURFACE = "#FBFDFF"
COLOR_A = "#2463A6"             # Group A: blue.
COLOR_B = "#C23B55"             # Group B: rose.
COLOR_DIFFERENCE = "#6B4FA1"   # Group B minus Group A.
COLOR_MEAN = "#176B87"
COLOR_BAND = "rgba(23,107,135,0.16)"

# ── Plot and processing defaults ───────────────────────────────────────────
DEFAULT_WINDOW_NT = 100         # Default long-sequence averaging window.
DEFAULT_STEP_NT = 1             # Step between adjacent windows.
SHOW_INDIVIDUAL_WINDOW_TRACES = False  # Mean ± SD is the uncluttered default.
CACHE_MAX_ENTRIES = 64          # Streamlit data-cache entry cap.
MAX_UPLOAD_MB = 5               # Web upload guidance; use notebook for larger data.

# ── CSS ────────────────────────────────────────────────────────────────────
APP_CSS = r"""
<style>
:root{--ink:#172033;--muted:#526174;--line:#d8e1eb;--surface:#fff;--accent:#1769aa;}
html,body,.stApp,button,input,textarea,select,[data-testid="stMarkdownContainer"]{
  font-family:Inter,ui-sans-serif,system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif!important;
  font-feature-settings:"kern" 1,"liga" 1;
}
p{line-height:1.58!important;color:#35445a;}
.small-muted{color:#637187!important;font-size:.91rem;line-height:1.5;}
.section-card{background:#fff;border:1px solid #dce4ed;border-radius:14px;padding:1rem 1.1rem;margin:.35rem 0 .8rem;box-shadow:0 2px 8px rgba(23,32,51,.045);}
.section-title{font-size:1.08rem;font-weight:760;letter-spacing:-.012em;color:#172033;margin-bottom:.3rem;}

html,body,.stApp,[data-testid="stAppViewContainer"],[data-testid="stMain"],[data-testid="stMainBlockContainer"]{width:100%!important;max-width:100%!important;margin:0!important;background:#f4f7fb!important;color:var(--ink);overflow-x:hidden!important;}
[data-testid="stAppViewBlockContainer"],.block-container{box-sizing:border-box!important;width:100%!important;max-width:100%!important;min-width:0!important;margin:0!important;padding:1rem 0 2rem!important;}
header[data-testid="stHeader"]{background:transparent!important;height:0!important;min-height:0!important;}
[data-testid="stToolbar"]{top:0!important;}
.element-container,.stMarkdown,.stTabs{width:100%;max-width:100%!important;}
h1,h2,h3{color:#172033;font-weight:800!important;letter-spacing:-.02em;}
/* Full-bleed brand banner. */
.hero{box-sizing:border-box;display:flex;align-items:center;justify-content:flex-start;gap:1.1rem;flex-wrap:wrap;width:100%;max-width:100%;min-height:82px;margin:0 0 1rem;padding:1.05rem clamp(1rem,2.2vw,2.2rem);border:2px solid #202b3d;border-radius:0 0 16px 16px;background:linear-gradient(112deg,#861426 0%,#b51f42 34%,#7136a0 69%,#087eae 100%);box-shadow:0 5px 18px rgba(23,32,51,.12);}
.hero .brand,.hero .tag{color:#fff!important;font-size:clamp(1.15rem,1.55vw,1.45rem)!important;line-height:1.25!important;}
.hero .brand{flex:0 0 auto;font-weight:900!important;white-space:nowrap;}
.hero .tag{flex:0 1 auto;font-weight:650!important;}
/* High-contrast, refined navigation. */
div[data-testid="stTabs"]{box-sizing:border-box;width:100%!important;max-width:100%!important;margin:0 0 .8rem!important;}
div[data-testid="stTabs"] [role="tablist"]{box-sizing:border-box;display:flex;flex-wrap:wrap;align-items:center;gap:8px!important;width:100%!important;min-height:72px;padding:9px 12px!important;background:#e8edf4!important;border:1.5px solid #253247!important;border-radius:14px!important;box-shadow:0 3px 12px rgba(23,32,51,.08)!important;}
div[data-testid="stTabs"] button[data-baseweb="tab"],div[data-testid="stTabs"] [role="tab"]{box-sizing:border-box;min-height:46px!important;padding:.62rem 1.15rem!important;color:#263449!important;background:#fff!important;border:1px solid #c1cad7!important;border-radius:10px!important;opacity:1!important;font-weight:700!important;box-shadow:none!important;transition:background .15s ease,border-color .15s ease,transform .15s ease;}
div[data-testid="stTabs"] button[data-baseweb="tab"] *,div[data-testid="stTabs"] [role="tab"] *{color:#263449!important;-webkit-text-fill-color:#263449!important;opacity:1!important;}
div[data-testid="stTabs"] button[data-baseweb="tab"]:hover,div[data-testid="stTabs"] [role="tab"]:hover{background:#f8fafc!important;border-color:#8b9bb0!important;transform:translateY(-1px);}
div[data-testid="stTabs"] button[data-baseweb="tab"][aria-selected="true"],div[data-testid="stTabs"] [role="tab"][aria-selected="true"]{color:#fff!important;background:linear-gradient(120deg,#861426,#c02650)!important;border:1px solid #861426!important;box-shadow:0 3px 9px rgba(134,20,38,.2)!important;}
div[data-testid="stTabs"] button[data-baseweb="tab"][aria-selected="true"] *,div[data-testid="stTabs"] [role="tab"][aria-selected="true"] *{color:#fff!important;-webkit-text-fill-color:#fff!important;}
div[data-testid="stTabPanel"],div[data-testid="stTabs"] [role="tabpanel"]{box-sizing:border-box;width:100%!important;max-width:100%!important;padding:0!important;margin:0!important;background:transparent!important;border:0!important;}
.page-head{box-sizing:border-box;display:block;width:100%;border:1.5px solid #253247;border-radius:12px;padding:.7rem 1rem;margin:.1rem 0 .85rem;color:#fff!important;font-size:1.2rem;font-weight:850;text-align:center;line-height:1.35;text-shadow:0 1px 2px #0004;}
.head-home{background:linear-gradient(110deg,#861426,#b51f42,#e58a91);}.head-upload{background:linear-gradient(110deg,#581c87,#7e22ce,#b78be5);}.head-results{background:linear-gradient(110deg,#14532d,#15803d,#75c994);}.head-advanced{background:linear-gradient(110deg,#854d0e,#ca8a04,#e9bd52);}.head-docs{background:linear-gradient(110deg,#075985,#0284c7,#75bde0);}
.section-card{box-sizing:border-box;width:100%;background:#fff;border:2px solid #c2cede;border-radius:14px;padding:.9rem 1.05rem;margin:.55rem 0;box-shadow:0 3px 12px rgba(23,32,51,.045);}.section-title{font-size:1.05rem;font-weight:850;border-left:4px solid #b51f42;padding-left:.65rem;margin-bottom:.5rem;}.info-card{background:#edf5ff;border:2px solid #a9c7e8;border-radius:11px;padding:.8rem 1rem;}.metric-card{background:#fff;border:2px solid #c2cede;border-radius:13px;padding:.7rem .9rem;min-height:95px;}.metric-label{font-size:.82rem;color:#526174;font-weight:700;}.metric-value{font-size:1.75rem;color:#172033;font-weight:850;}
section[data-testid="stFileUploader"]{background:#fffaf0!important;border:1.5px dashed #c18a24!important;border-radius:12px!important;padding:.6rem!important;}section[data-testid="stFileUploader"] button{background:#9b6a13!important;color:white!important;font-weight:750!important;}
.stButton>button,.stDownloadButton>button{border-radius:9px;font-weight:750;border:1px solid #c1cad7;}div[data-testid="stExpander"]{border:2px solid #c2cede;border-radius:12px;background:#fff;}div[data-testid="stDataFrame"]{border:2px solid #c2cede;border-radius:10px;}.small-muted{color:#64748b;font-size:.84rem;}
@media(max-width:760px){[data-testid="stAppViewBlockContainer"],.block-container{padding-top:.6rem!important;}.hero{gap:.45rem;align-items:flex-start;border-radius:0 0 13px 13px;padding:.85rem 1rem;}.hero .brand,.hero .tag{font-size:1.08rem!important;}div[data-testid="stTabs"] [role="tablist"]{gap:6px!important;}div[data-testid="stTabs"] button[data-baseweb="tab"],div[data-testid="stTabs"] [role="tab"]{min-height:40px!important;padding:.45rem .65rem!important;font-size:.84rem!important;}}
/* Tunable component finish: thick outlines, pale surfaces, clear focus states. */
[data-testid="stTextInput"] input,[data-testid="stTextArea"] textarea,[data-testid="stNumberInput"] input,[data-testid="stSelectbox"]>div,[data-testid="stMultiSelect"]>div{border:2px solid #bdcadb!important;border-radius:11px!important;background:#fbfdff!important;}
[data-testid="stTextInput"] input:focus,[data-testid="stTextArea"] textarea:focus,[data-testid="stNumberInput"] input:focus{border-color:#557da8!important;box-shadow:0 0 0 3px #dceafa!important;}
[data-testid="stCheckbox"] label,[data-testid="stRadio"] label,[data-testid="stToggle"] label{font-weight:650!important;color:#263449!important;}
[data-testid="stCheckbox"] [role="checkbox"],[data-testid="stToggle"] button{border:2px solid #91a5bd!important;}
.stButton>button,.stDownloadButton>button{min-height:2.75rem!important;border:2px solid #9eb1c8!important;border-radius:11px!important;background:#f1f6fc!important;color:#1c2c42!important;box-shadow:0 2px 0 #d2dce8!important;transition:all .15s ease!important;}
.stButton>button[kind="primary"]{background:linear-gradient(110deg,#e7f0fb,#fceef1)!important;border:2px solid #9b5870!important;color:#5e2439!important;font-weight:850!important;}
.stButton>button:hover,.stDownloadButton>button:hover{border-color:#557da8!important;transform:translateY(-1px)!important;}
[data-testid="stAlert"]{border:2px solid #c2cede!important;border-radius:12px!important;}
[data-testid="stExpander"]{border:2px solid #c2cede!important;border-radius:12px!important;background:#fbfdff!important;}
[data-testid="stDataFrame"]{border:2px solid #c2cede!important;border-radius:11px!important;overflow:hidden!important;}
[data-testid="stFileUploader"]{background:#f8fbff!important;border:2px dashed #9eb1c8!important;border-radius:13px!important;}

/* Final restrained pastel theme: preserve contrast while reducing saturation. */
.hero{background:linear-gradient(112deg,#e8f1fb 0%,#f0eafa 52%,#e7f5f1 100%)!important;border:2px solid #9fb2c8!important;box-shadow:0 5px 18px rgba(42,65,91,.08)!important;}
.hero .brand,.hero .tag{color:#20334b!important;text-shadow:none!important;}
div[data-testid="stTabs"] [role="tablist"]{background:#edf2f8!important;border:2px solid #b8c6d8!important;}
div[data-testid="stTabs"] button[data-baseweb="tab"][aria-selected="true"],div[data-testid="stTabs"] [role="tab"][aria-selected="true"]{background:linear-gradient(120deg,#dceafb,#f5e6ed)!important;border:2px solid #9fb2c8!important;color:#20334b!important;box-shadow:0 2px 7px rgba(42,65,91,.08)!important;}
div[data-testid="stTabs"] button[data-baseweb="tab"][aria-selected="true"] *,div[data-testid="stTabs"] [role="tab"][aria-selected="true"] *{color:#20334b!important;-webkit-text-fill-color:#20334b!important;}
.page-head{color:#24364b!important;text-shadow:none!important;border:2px solid #b8c6d8!important;background:#edf3fa!important;}
.head-home{background:linear-gradient(110deg,#e7effb,#f4eaf4)!important;}.head-upload{background:linear-gradient(110deg,#eee9fa,#e7f1fb)!important;}.head-results{background:linear-gradient(110deg,#e5f3ec,#eef7f0)!important;}.head-advanced{background:linear-gradient(110deg,#fbf1df,#f6f3e7)!important;}.head-docs{background:linear-gradient(110deg,#e5f1f7,#e9f4f5)!important;}

</style>
"""


# Three-mode descriptor grouping and provenance-panel presentation.
DEFORMATION_MODE_ORDER = ("Bending", "Twisting", "Stretching")
MODE_COLORS = {"Bending":"#2166ac", "Twisting":"#1b9e91", "Stretching":"#d95f5f"}
SHOW_PHYSICAL_PROVENANCE = True
