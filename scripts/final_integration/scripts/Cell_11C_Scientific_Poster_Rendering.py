# ============================================================
# PHASE 7 - CELL 11C
# SCIENTIFIC POSTER DESIGN AND RENDERING
# ============================================================

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import textwrap
import hashlib
import time

from PIL import Image
from IPython.display import display

start = time.time()

# ============================================================
# 1. PATHS
# ============================================================

PROJECT = (Path(__import__("os").environ["MS_PROJECT_ROOT"]).expanduser().resolve())
FINAL = PROJECT / "final_integration"
OUT = FINAL / "poster"

SELECTED = OUT / "selected_figures"
RENDERED = OUT / "rendered"

RENDERED.mkdir(parents=True, exist_ok=True)

selection = pd.read_csv(
    OUT / "Poster_Selected_Figures.csv"
)

assert len(selection) == 8
assert selection["Panel"].is_unique

# ============================================================
# 2. VERIFY SELECTED FIGURES
# ============================================================

def sha256_file(path):

    h = hashlib.sha256()

    with open(path, "rb") as f:

        for block in iter(
            lambda: f.read(1024 * 1024),
            b""
        ):
            h.update(block)

    return h.hexdigest()


panel_paths = {}

for _, row in selection.iterrows():

    path = SELECTED / row["Poster_file"]

    assert path.exists(), f"Missing: {path}"

    assert sha256_file(path) == row["SHA256"], (
        f"Integrity mismatch: {path.name}"
    )

    panel_paths[row["Panel"]] = path

print("Verified poster panels:", len(panel_paths))

# ============================================================
# 3. POSTER CONTENT
# ============================================================

TITLE = (
    "Cell-Type-Dependent Metabolic Remodeling "
    "in Multiple Sclerosis"
)

SUBTITLE = (
    "Integrative Transcriptomic Analysis, Explainable "
    "Machine Learning, and Structure-Based Exploration "
    "of Candidate Targets"
)

AUTHOR = "Yekta Soltani Tehrani"

AFFILIATION = (
    "Research poster draft | "
    "Author affiliations and contributions pending confirmation"
)

background = (
    "Multiple sclerosis (MS) is a chronic inflammatory "
    "and neurodegenerative disorder involving complex "
    "interactions between immune and glial cells. "
    "Cell-type-dependent metabolic alterations may "
    "contribute to lesion-associated cellular dysfunction."
)

objective = (
    "To investigate differential metabolic remodeling "
    "between myeloid cells and astrocytes in chronic "
    "active MS lesions and integrate computational "
    "evidence to prioritize candidate genes."
)

methods = (
    "Discovery: GSE279180 (10 donors).\n"
    "External assessment: GSE180759 (7 donors).\n"
    "Spatial analysis: four tissue samples "
    "(three controls and one MS sample).\n"
    "Donor-level pseudobulk analysis, pathway enrichment, "
    "regularized logistic regression, protein interaction "
    "networks, spatial robustness analysis and molecular "
    "docking."
)

captions = {

    "A": (
        "Interaction-based enrichment highlighted "
        "oxidative phosphorylation and fatty acid "
        "metabolism."
    ),

    "B": (
        "Donor-level metabolic contrasts supported "
        "cell-type-dependent remodeling, with partial "
        "directional replication externally."
    ),

    "C": (
        "External classification was exploratory. "
        "Technical covariates also demonstrated "
        "predictive information."
    ),

    "D": (
        "Standardized coefficients characterized "
        "the contribution of Core8 features to "
        "logistic regression predictions."
    ),

    "E": (
        "Integrated evidence supported exploratory "
        "prioritization of COX4I1, ACAT1, ATP5F1D "
        "and MDH1."
    ),

    "F": (
        "Spatial associations were substantially "
        "attenuated after adjustment for "
        "quality-related covariates."
    ),

    "G": (
        "Predicted MDH1 binding pose of CHEMBL4068781 "
        "visualized using PyMOL. Nearby residues "
        "are not evidence of confirmed interactions."
    ),

    "H": (
        "Docking scores were not significantly "
        "associated with experimental IC50 values "
        "(Spearman rho = -0.536, p = 0.215; n = 7)."
    )
}

conclusion = (
    "The integrated analysis supports a hypothesis "
    "of cell-type-dependent metabolic remodeling "
    "in chronic active MS lesions. Oxidative "
    "phosphorylation and fatty acid metabolism "
    "emerged as candidate biological processes. "
    "Prioritized genes and predicted ligand poses "
    "provide hypotheses for future experimental "
    "investigation."
)

limitations = (
    "Small donor cohorts and retrospective feature "
    "selection limit generalizability.\n\n"
    "Technical confounding may influence "
    "transcriptomic and ML results.\n\n"
    "Spatial disease-level inference is limited "
    "by the availability of only one MS sample.\n\n"
    "Candidate genes and docking poses are not "
    "experimentally validated therapeutic targets."
)

# ============================================================
# 4. DESIGN SETTINGS
# ============================================================

WIDTH_MM = 1189
HEIGHT_MM = 841

WIDTH_IN = WIDTH_MM / 25.4
HEIGHT_IN = HEIGHT_MM / 25.4

NAVY = "#18374B"
TEAL = "#287D83"
DARK = "#243746"
LIGHT = "#F2F7F8"
WHITE = "#FFFFFF"
BORDER = "#D5E1E5"

plt.rcParams.update({

    "font.family": "DejaVu Sans",

    "pdf.fonttype": 42,

    "font.size": 24,

    "figure.facecolor": WHITE
})

fig = plt.figure(
    figsize=(WIDTH_IN, HEIGHT_IN),
    facecolor=WHITE
)

ax = fig.add_axes([0, 0, 1, 1])

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")

# ============================================================
# 5. DESIGN HELPERS
# ============================================================

def rectangle(x, y, w, h, color, edge=None):

    patch = patches.Rectangle(

        (x, y),
        w,
        h,

        facecolor=color,

        edgecolor=edge if edge else color,

        linewidth=1.2
    )

    ax.add_patch(patch)


def section_header(x, top, w, title):

    height = 0.022

    rectangle(
        x,
        top - height,
        w,
        height,
        TEAL
    )

    ax.text(

        x + 0.008,
        top - height / 2,

        title,

        fontsize=29,
        fontweight="bold",
        color=WHITE,

        ha="left",
        va="center"
    )


def text_section(
    x, top, w, h, title, body,
    fontsize=24, wrap_width=67
):

    rectangle(
        x,
        top - h,
        w,
        h,
        LIGHT,
        BORDER
    )

    section_header(
        x, top, w, title
    )

    wrapped = "\n".join(

        textwrap.fill(
            paragraph,
            width=wrap_width
        )

        for paragraph in body.split("\n")
    )

    ax.text(

        x + 0.009,
        top - 0.029,

        wrapped,

        fontsize=fontsize,
        color=DARK,

        ha="left",
        va="top",

        linespacing=1.22
    )


def image_panel(
    x, top, w, h, panel, title
):

    rectangle(

        x,
        top - h,
        w,
        h,
        WHITE,
        BORDER
    )

    section_header(

        x,
        top,
        w,

        f"{panel}. {title}"
    )

    caption_h = 0.042

    image_top = top - 0.025

    image_bottom = (
        top - h + caption_h
    )

    image_h = image_top - image_bottom

    assert image_h > 0

    image_ax = fig.add_axes([

        x + 0.005,

        image_bottom,

        w - 0.010,

        image_h
    ])

    with Image.open(
        panel_paths[panel]
    ) as image:

        image_ax.imshow(
            image.convert("RGB")
        )

    image_ax.axis("off")

    ax.text(

        x + 0.009,

        top - h + caption_h - 0.003,

        textwrap.fill(
            captions[panel],
            width=77
        ),

        fontsize=19,

        color=DARK,

        ha="left",
        va="top",

        linespacing=1.12
    )

# ============================================================
# 6. POSTER HEADER
# ============================================================

rectangle(
    0, 0.865, 1, 0.135, NAVY
)

ax.text(

    0.5, 0.966,

    TITLE,

    fontsize=65,

    fontweight="bold",

    color=WHITE,

    ha="center",
    va="center"
)

ax.text(

    0.5, 0.929,

    SUBTITLE,

    fontsize=34,

    color="#DCE8EE",

    ha="center",
    va="center"
)

ax.text(

    0.5, 0.898,

    AUTHOR,

    fontsize=31,

    fontweight="bold",

    color=WHITE,

    ha="center",
    va="center"
)

ax.text(

    0.5, 0.878,

    AFFILIATION,

    fontsize=19,

    color="#DCE8EE",

    ha="center",
    va="center"
)

# ============================================================
# 7. COLUMN GEOMETRY
# ============================================================

margin = 0.016
gap = 0.012

column_w = (
    1 - 2 * margin - 2 * gap
) / 3

x1 = margin
x2 = x1 + column_w + gap
x3 = x2 + column_w + gap

top = 0.851

# ============================================================
# 8. COLUMN 1
# BACKGROUND, METHODS AND TRANSCRIPTOMICS
# ============================================================

text_section(

    x1, top, column_w, 0.105,

    "Background",

    background,

    fontsize=23
)

text_section(

    x1, 0.738, column_w, 0.090,

    "Research Objective",

    objective,

    fontsize=23
)

text_section(

    x1, 0.640, column_w, 0.137,

    "Materials and Methods",

    methods,

    fontsize=22
)

image_panel(

    x1, 0.495, column_w, 0.205,

    "A",

    "Metabolic Pathway Enrichment"
)

image_panel(

    x1, 0.282, column_w, 0.215,

    "B",

    "Donor-Level Remodeling"
)

# ============================================================
# 9. COLUMN 2
# MACHINE LEARNING AND INTEGRATED EVIDENCE
# ============================================================

image_panel(

    x2, top, column_w, 0.190,

    "C",

    "External ML Performance"
)

image_panel(

    x2, 0.653, column_w, 0.190,

    "D",

    "Explainable Machine Learning"
)

image_panel(

    x2, 0.455, column_w, 0.190,

    "E",

    "Candidate Prioritization"
)

image_panel(

    x2, 0.257, column_w, 0.190,

    "F",

    "Spatial Robustness"
)

# ============================================================
# 10. COLUMN 3
# STRUCTURAL BIOINFORMATICS AND CONCLUSION
# ============================================================

image_panel(

    x3, top, column_w, 0.240,

    "G",

    "MDH1 Structural Visualization"
)

image_panel(

    x3, 0.603, column_w, 0.230,

    "H",

    "Docking and Biochemical Potency"
)

text_section(

    x3, 0.365, column_w, 0.130,

    "Conclusion",

    conclusion,

    fontsize=23
)

text_section(

    x3, 0.227, column_w, 0.160,

    "Limitations",

    limitations,

    fontsize=22
)

# ============================================================
# 11. FOOTER
# ============================================================

rectangle(

    0, 0, 1, 0.053, NAVY
)

ax.text(

    0.020, 0.035,

    "Data sources: NCBI GEO GSE279180 and GSE180759"
    " | UniProt | STRING | IntAct | Open Targets"
    " | ChEMBL | RCSB PDB",

    fontsize=21,

    color=WHITE,

    ha="left",
    va="center"
)

ax.text(

    0.020, 0.015,

    "Research draft - references, authorship, "
    "affiliations and public code availability "
    "require final confirmation.",

    fontsize=19,

    color="#DCE8EE",

    ha="left",
    va="center"
)

# ============================================================
# 12. CHECK TEXT BOUNDARIES
# ============================================================

fig.canvas.draw()

renderer = fig.canvas.get_renderer()

figure_bbox = fig.bbox

overflow = []

for text in ax.texts:

    bbox = text.get_window_extent(
        renderer=renderer
    )

    if (

        bbox.x0 < figure_bbox.x0

        or bbox.y0 < figure_bbox.y0

        or bbox.x1 > figure_bbox.x1

        or bbox.y1 > figure_bbox.y1
    ):

        overflow.append(
            text.get_text()[:100]
        )

print(
    "Text outside page:",
    len(overflow)
)

# ============================================================
# 13. EXPORT POSTER
# ============================================================

pdf_path = (
    RENDERED /
    "MS_Research_Poster_A0_Draft.pdf"
)

png_path = (
    RENDERED /
    "MS_Research_Poster_A0_Draft.png"
)

preview_path = (
    RENDERED /
    "MS_Research_Poster_Preview.png"
)

fig.savefig(

    pdf_path,

    format="pdf",

    facecolor=WHITE
)

fig.savefig(

    png_path,

    dpi=150,

    facecolor=WHITE
)

plt.close(fig)

# ============================================================
# 14. GENERATE LIGHTWEIGHT PREVIEW
# ============================================================

with Image.open(png_path) as image:

    width, height = image.size

    preview = image.copy()

    preview.thumbnail(
        (1800, 1300)
    )

    preview.save(preview_path)

    preview.close()

print("\nPOSTER PREVIEW\n")

display(
    Image.open(preview_path)
)

# ============================================================
# 15. SAVE POSTER CONTENT
# ============================================================

content = [

    TITLE,
    SUBTITLE,
    AUTHOR,
    AFFILIATION,

    "\nBACKGROUND\n" + background,

    "\nOBJECTIVE\n" + objective,

    "\nMETHODS\n" + methods
]

for panel, caption in captions.items():

    content.append(

        f"\nPANEL {panel}\n{caption}"
    )

content.extend([

    "\nCONCLUSION\n" + conclusion,

    "\nLIMITATIONS\n" + limitations
])

content_path = (
    RENDERED /
    "Poster_Scientific_Content.txt"
)

content_path.write_text(

    "\n\n".join(content),

    encoding="utf-8"
)

# ============================================================
# 16. FINAL FILE VALIDATION
# ============================================================

files = [

    pdf_path,

    png_path,

    preview_path,

    content_path
]

audit = pd.DataFrame([

    {

        "File": path.name,

        "Exists": path.exists(),

        "Size_MB": round(

            path.stat().st_size /
            (1024 ** 2), 3

        ) if path.exists() else 0,

        "Nonempty": (

            path.exists()

            and path.stat().st_size > 0
        )
    }

    for path in files
])

with Image.open(png_path) as image:

    image.verify()

expected_width = WIDTH_IN * 150
expected_height = HEIGHT_IN * 150

dimensions_valid = (

    abs(width - expected_width) <= 2

    and abs(height - expected_height) <= 2
)

checks = [

    (
        "Eight verified source panels",
        len(panel_paths) == 8
    ),

    (
        "All output files nonempty",
        audit["Nonempty"].all()
    ),

    (
        "PNG dimensions consistent with A0",
        dimensions_valid
    ),

    (
        "No text outside page boundary",
        len(overflow) == 0
    ),

    (
        "PNG successfully decoded",
        True
    )
]

validation = pd.DataFrame(

    checks,

    columns=["Check", "Passed"]
)

audit.to_csv(

    RENDERED /
    "Poster_Output_Inventory.csv",

    index=False
)

validation.to_csv(

    RENDERED /
    "Poster_Rendering_Validation.csv",

    index=False
)

print("\nPOSTER OUTPUT INVENTORY\n")
display(audit)

print("\nPOSTER VALIDATION\n")
display(validation)

if overflow:

    print("\nTEXT OVERFLOW WARNINGS")

    for item in overflow:
        print(item)

# ============================================================
# 17. FINAL SUMMARY
# ============================================================

print("\n" + "=" * 55)
print("FINAL CELL 11C SUMMARY")
print("=" * 55)

print("Poster size: A0 Landscape")
print("Poster dimensions: 1189 x 841 mm")
print("Poster columns: 3")
print("Scientific panels:", len(panel_paths))

print("PDF saved:", pdf_path.exists())
print("PNG saved:", png_path.exists())

print(
    "PNG dimensions:",
    width, "x", height
)

print("PNG resolution: 150 DPI")

print(
    "Preview saved:",
    preview_path.exists()
)

print(
    "Validation:",
    validation["Passed"].sum(),
    "/", len(validation)
)

print("Manual visual approval: PENDING")
print("Publication readiness: DRAFT")
print("Author affiliation: CONFIRMATION REQUIRED")
print("References: FINAL VERIFICATION REQUIRED")

print("Original figures modified: NO")
print("Previous analyses repeated: NO")
print("Molecular docking repeated: NO")
print("PyMOL rendering repeated: NO")
print("New downloads: 0")
print("New packages installed: NO")

print(

    "Elapsed seconds:",

    round(time.time() - start, 2)
)

print("\nOutput:", RENDERED)

if validation["Passed"].all():

    print("\nCELL 11C COMPLETED")

else:

    print("\nCELL 11C REQUIRES REVIEW")