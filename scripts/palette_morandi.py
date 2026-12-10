# -*- coding: utf-8 -*-
"""
palette_morandi.py
Shared low-saturation Morandi publication color palette and Matplotlib font configuration
for Figure 4, Figure 5, and Supplementary Figures.
"""
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parent.parent / ".mpl_cache"))

import matplotlib as mpl


def setup_pub_rcparams():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 6.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
    })


# Typography and line ink colors
INK_DARK    = "#1E293B"
INK_BODY    = "#334155"
INK_MUTED   = "#64748B"
INK_LIGHT   = "#94A3B8"
TREE_STROKE = "#475569"
GRID_RULE   = "#E2E8F0"

# Ring 1: Host Vibrio species (low-saturation palette)
SPECIES_PALETTE = {
    "Vibrio alginolyticus":    "#3B7A69",  # sage green
    "Vibrio parahaemolyticus": "#D9884A",  # warm apricot
    "Vibrio diabolicus":       "#C47F84",  # dusty rose
    "Vibrio harveyi":          "#7E6EA3",  # muted violet
    "Vibrio campbellii":       "#6C7A89",  # steel slate
    "Vibrio cholerae":         "#B85A52",  # muted terracotta
    "Vibrio vulnificus":       "#5BA39D",  # sea-salt teal
    "Vibrio fluvialis":        "#C9A857",  # soft wheat gold
    "Vibrio anguillarum":      "#7398B8",  # misty sky blue
    "Vibrio proteolyticus":    "#8D6E63",  # warm taupe
    "Vibrio mediterranei":     "#95A58E",  # olive grey-green
}
COL_OTHER_VIBRIO = "#E2E6EA"

# Ring 2: Host VpsR amino acid identity gradient
COL_VPSR = {
    "ge77":  "#5C85AD",
    "60-77": "#96B4CE",
    "45-60": "#CBDCEB",
    "abs":   "#F4F6F8",
}

# Ring 3: VpsR 23-residue Dgc137-PAS docking interface conservation
COL_IFACE = {
    "high": "#4F9A94",  # >=90% (21-23/23)
    "mid":  "#A8D5CF",  # 75-89% (18-20/23)
    "low":  "#F4F6F8",
}

# Ring 4: Dgc137 presence / absence
COL_DGC = {
    "Present": "#C86446",  # terracotta red (full-length Dgc137 homolog present)
    "Absent":  "#F7F8FA",
}

# Ring 5 & Fig. 4D/e carrier locus colors
COL_CARRIER = {
    "trmA_gi":    "#7A68A6",  # trmA-site GI (n=29)
    "integron":   "#4B929B",  # Chromosomal integron (n=10)
    "cdr_gi":     "#CF7856",  # cdr-site GI (n=2)
    "trnL_islet": "#9A8575",  # trnL-site islet (n=1)
    "Absent":     "#F8FAFC",
}

# Ring 6: Biofilm-assayed isolates (n=19) radial markers
COL_TESTED_TICK = "#B65A7D"

# Synteny gene arrow colors
COL_GENE = {
    "integrase":    "#6AA6CE",  # integrase / RDF / intS / intI / intV
    "dgc137":       "#C85B3C",  # dgc137 cargo gene highlight
    "cdr_gi":       "#4B9A93",  # island-encoded cdr copy
    "trna":         "#C26A85",  # trnL (tRNA-Leu)
    "ggdef_other":  "#8A77B3",  # other GGDEF
    "rm":           "#4E6D87",  # R-M defense
    "dmso":         "#5A9E94",  # DMSO reductase
    "transposase":  "#D9AF5B",  # transposase / IS
    "inovirus":     "#58967B",  # inovirus Gp2
    "radc":         "#C6809E",  # radC
    "lpob":         "#9B725B",  # lpoB
    "anchor":       "#334155",  # chromosomal anchor genes
    "known_func":   "#AEB8C2",  # other annotated genes
    "hypothetical": "#E6EBF0",  # hypothetical ORF
}

# Reference strain Va43097 subtle highlight background
REF_HIGHLIGHT_BG   = "#FDF8E6"
REF_HIGHLIGHT_EDGE = "#E5C158"
