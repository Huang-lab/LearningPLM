#!/usr/bin/env python3
"""
Generate publication-quality 3D protein structure panel (A–D).
MC4R, SRC, PTEN, HXK4 — domains coloured and labelled using AlphaFold models.

Label placement uses a two-pass render strategy:
  Pass 1  Fast (no ray-tracing) with unique marker colours → detect exact pixel
          centroid of each domain in the rendered image.
  Pass 2  Full quality ray-traced image with publication colours.
  Labels  Added in matplotlib using the pixel centroids from Pass 1.
"""
import os, tempfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from PIL import Image
import pymol2

# ── Paths ──────────────────────────────────────────────────────────────────────
REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AF_DIR   = os.path.join(REPO_DIR, 'data', 'pdb', 'alphafold')
OUT_DIR  = os.path.dirname(os.path.abspath(__file__))
DOM_CSV  = os.path.join(REPO_DIR, 'output', 'data', 'protein_landscape_domains.csv')
TMP_DIR  = tempfile.gettempdir()

PROTEINS   = ['MC4R', 'SRC', 'PTEN', 'HXK4']
STRUCTURES = {
    'MC4R': os.path.join(AF_DIR, 'AF-P32245-F1-v6.pdb'),
    'SRC':  os.path.join(AF_DIR, 'AF-P12931-F1-v6.pdb'),
    'PTEN': os.path.join(AF_DIR, 'AF-P60484-F1-v6.pdb'),
    'HXK4': os.path.join(AF_DIR, 'AF-P35557-F1-v6.pdb'),
}

RENDER_W = 1400
RENDER_H = 1400

# ── Domain labels ──────────────────────────────────────────────────────────────
LABELS_TO_SHOW = {
    'MC4R': ['ECD', 'ICL2', 'ECL3', 'TM6', 'TM7'],
    'SRC':  ['SH3', 'SH2', 'Kinase'],
    'PTEN': ['Phosphatase domain', 'Linker', 'C2 domain', 'C-terminal tail'],
    'HXK4': ['Small domain', 'Hinge 1', 'Large domain (N‑lobe)',
              'Hinge 2', 'Large domain (C‑lobe)', 'C‑terminal tail'],
}

SHORT_NAMES = {
    'Phosphatase domain':         'Phosphatase',
    'Large domain (N‑lobe)': 'N-lobe',
    'Large domain (C‑lobe)': 'C-lobe',
    'C‑terminal tail':       'C-tail',
    'C-terminal tail':            'C-tail',
}

# ── Publication colours (colorblind-friendly Wong palette) ────────────────────
DOM_COLORS = {
    # MC4R
    'ECD':    '#D55E00',
    'ICL2':   '#E69F00',
    'ECL3':   '#009E73',
    'TM6':    '#CC79A7',
    'TM7':    '#56B4E9',
    'TM1': '#0072B2', 'TM2': '#0072B2', 'TM3': '#0072B2',
    'TM4': '#0072B2', 'TM5': '#0072B2',
    'ICL1': '#CCCCCC', 'ICL3': '#CCCCCC', 'ICL4': '#CCCCCC',
    'ECL2': '#CCCCCC', 'C-tail': '#999999',
    # SRC
    'SH3':    '#D55E00',
    'SH2':    '#0072B2',
    'Kinase': '#009E73',
    # PTEN
    'Phosphatase domain': '#D55E00',
    'Linker':             '#E69F00',
    'C2 domain':          '#0072B2',
    'C-terminal tail':    '#CC79A7',
    # HXK4
    'Small domain':               '#D55E00',
    'Hinge 1':                    '#E69F00',
    'Large domain (N‑lobe)': '#0072B2',
    'Hinge 2':                    '#E69F00',
    'Large domain (C‑lobe)': '#009E73',
    'C‑terminal tail':       '#999999',
}

# Unique pure marker colours for Pass 1 (one per labelled domain, max 8)
_MARKERS = [
    (220,  20,  20),   # red
    ( 20, 180,  20),   # green
    ( 20,  20, 220),   # blue
    (220, 140,   0),   # orange
    (160,   0, 160),   # purple
    (  0, 180, 180),   # cyan
    (220,  20, 140),   # pink
    (100, 100,   0),   # olive
]

# orient-selection and post-rotate per protein
ORIENT_SEL = {
    'MC4R': 'resi 36-305',
    'SRC':  None,
    'PTEN': None,
    'HXK4': None,
}
POST_ROTATE = {
    'MC4R': [('y', 20), ('x', -10)],
    'SRC':  [('y', -30)],
    'PTEN': [('y', 15)],
    'HXK4': [('y', -20), ('x', 5)],
}

# Per-domain pixel nudge (applied AFTER the outward push) — fine-tune overlaps
LABEL_NUDGE = {
    'MC4R': {'TM7': (30, -20), 'TM6': (0, 20), 'ICL2': (-30, 0)},
    'SRC':  {},
    'PTEN': {'Linker': (20, -20)},
    'HXK4': {'Hinge 1': (0, 30), 'Hinge 2': (0, -30), 'Large domain (N‑lobe)': (0, 50)},
}

OUTWARD_PX = 90    # pixels to push label away from protein centre


# ── Utilities ─────────────────────────────────────────────────────────────────
def hex_to_rgb01(h):
    h = h.lstrip('#')
    return [int(h[i:i+2], 16) / 255.0 for i in (0, 2, 4)]


def find_color_centroid(img_rgb, target, tol=35):
    """Return (cx_px, cy_px) centroid of pixels matching target RGB, or None."""
    r, g, b = target
    mask = ((np.abs(img_rgb[:, :, 0].astype(int) - r) < tol) &
            (np.abs(img_rgb[:, :, 1].astype(int) - g) < tol) &
            (np.abs(img_rgb[:, :, 2].astype(int) - b) < tol))
    if mask.sum() < 10:
        return None
    ys, xs = np.where(mask)
    return float(np.mean(xs)), float(np.mean(ys))


# ── Per-protein PyMOL setup (shared between both render passes) ───────────────
def _setup_pymol(cmd, protein, prot_domains):
    """Load, orient, and display the protein."""
    cmd.load(STRUCTURES[protein], protein)

    if protein == 'SRC':
        cmd.hide('everything', f'{protein} and resi 1-83')

    cmd.hide('everything', protein)
    cmd.show('cartoon', protein)
    cmd.bg_color('white')
    cmd.set('orthoscopic',           1)
    cmd.set('cartoon_fancy_helices', 1)
    cmd.set('cartoon_smooth_loops',  1)
    cmd.set('cartoon_loop_quality', 10)
    cmd.set('cartoon_tube_radius',  0.25)

    orient_sel = ORIENT_SEL.get(protein)
    if orient_sel:
        cmd.orient(f'{protein} and {orient_sel}')
    else:
        cmd.orient(protein)

    for axis, deg in POST_ROTATE.get(protein, []):
        cmd.rotate(axis, deg, protein)

    # MC4R: ensure N-terminus (extracellular / ECD) is at the top
    if protein == 'MC4R':
        ecd_ca   = cmd.get_coords(f'{protein} and resi 1-35  and name CA')
        ctail_ca = cmd.get_coords(f'{protein} and resi 306-332 and name CA')
        if (ecd_ca is not None and ctail_ca is not None
                and len(ecd_ca) and len(ctail_ca)):
            vtmp = cmd.get_view()
            Rtmp = np.array(vtmp[0:9]).reshape(3, 3)
            orig = np.array(vtmp[12:15])
            ecd_y  = float(np.mean([(Rtmp @ (c - orig))[1] for c in ecd_ca]))
            cta_y  = float(np.mean([(Rtmp @ (c - orig))[1] for c in ctail_ca]))
            if ecd_y < cta_y:
                cmd.rotate('x', 180, protein)

    cmd.zoom(protein, buffer=5)


# ── Main render function ───────────────────────────────────────────────────────
def render_protein(protein, domains_df):
    """
    Returns (img_rgb_array, label_info_dict).
    label_info_dict: {domain_name: {'domain_px', 'label_px', 'color'}}
    """
    prot_domains  = domains_df[domains_df['assay_source'] == protein].copy()
    labels_wanted = set(LABELS_TO_SHOW[protein])
    labeled_rows  = prot_domains[prot_domains['name'].isin(labels_wanted)]

    # Assign unique marker colour to each labelled domain
    dom_to_marker = {
        row['name']: _MARKERS[i % len(_MARKERS)]
        for i, (_, row) in enumerate(labeled_rows.iterrows())
    }

    mk_path  = os.path.join(TMP_DIR, f'_mk_{protein}.png')
    img_path = os.path.join(TMP_DIR, f'_img_{protein}.png')

    # ── Pass 1 : fast flat render with marker colours ─────────────────────────
    with pymol2.PyMOL() as pm:
        cmd = pm.cmd
        _setup_pymol(cmd, protein, prot_domains)

        cmd.color('gray85', protein)
        for dom, mk in dom_to_marker.items():
            row  = prot_domains[prot_domains['name'] == dom].iloc[0]
            ckey = f'mk_{"".join(c if c.isalnum() else "_" for c in dom)}'
            cmd.set_color(ckey, [v / 255.0 for v in mk])
            cmd.color(ckey, f'{protein} and resi {row["start"]}-{row["end"]}')

        # Flat lighting so marker colours are unambiguous
        cmd.set('ambient',      1.0)
        cmd.set('spec_reflect', 0.0)
        cmd.set('ray_shadows',  0)
        # Fast render (no ray-tracing)
        cmd.png(mk_path, RENDER_W, RENDER_H, dpi=72, ray=0)

    # Detect pixel centroids from marker image
    mk_img = np.array(Image.open(mk_path).convert('RGB'))
    domain_px = {}
    for dom, mk in dom_to_marker.items():
        pos = find_color_centroid(mk_img, mk)
        if pos is not None:
            domain_px[dom] = pos
        else:
            print(f'  WARNING: could not detect marker for {protein}/{dom}')

    try:
        os.remove(mk_path)
    except OSError:
        pass

    # ── Pass 2 : full quality ray-traced render ───────────────────────────────
    with pymol2.PyMOL() as pm:
        cmd = pm.cmd
        _setup_pymol(cmd, protein, prot_domains)

        cmd.color('gray80', protein)
        for _, row in prot_domains.iterrows():
            dom  = row['name']
            color = DOM_COLORS.get(dom, '#BBBBBB')
            ckey = 'c_' + ''.join(c if c.isalnum() else '_' for c in dom)
            cmd.set_color(ckey, hex_to_rgb01(color))
            cmd.color(ckey, f'{protein} and resi {row["start"]}-{row["end"]}')

        cmd.set('ray_trace_mode',      1)
        cmd.set('ray_shadows',         0)
        cmd.set('ray_opaque_background', 1)
        cmd.set('ambient',             0.40)
        cmd.set('antialias',           2)
        cmd.set('spec_reflect',        0.25)

        cmd.ray(RENDER_W, RENDER_H)
        cmd.png(img_path, dpi=300)

    img = np.array(Image.open(img_path).convert('RGB'))
    try:
        os.remove(img_path)
    except OSError:
        pass

    # ── Build label positions ─────────────────────────────────────────────────
    nudges = LABEL_NUDGE.get(protein, {})

    # Protein centre = centroid of detected domain pixel positions
    if domain_px:
        cxs = [p[0] for p in domain_px.values()]
        cys = [p[1] for p in domain_px.values()]
        cx_prot, cy_prot = np.mean(cxs), np.mean(cys)
    else:
        cx_prot, cy_prot = RENDER_W / 2, RENDER_H / 2

    label_info = {}
    for dom, dpx in domain_px.items():
        dx = dpx[0] - cx_prot
        dy = dpx[1] - cy_prot
        norm = np.hypot(dx, dy) + 1e-6
        nudge = nudges.get(dom, (0, 0))
        lpx = dpx[0] + (dx / norm) * OUTWARD_PX + nudge[0]
        lpy = dpx[1] + (dy / norm) * OUTWARD_PX + nudge[1]
        label_info[dom] = {
            'domain_px': dpx,
            'label_px':  (lpx, lpy),
            'color':     DOM_COLORS.get(dom, '#333333'),
        }

    return img, label_info


# ── Panel composition ──────────────────────────────────────────────────────────
def make_panel(images, label_infos):
    FIG_W  = 7.2
    CELL_W = FIG_W / 2
    CELL_H = CELL_W * (RENDER_H / RENDER_W)
    FIG_H  = CELL_H * 2

    fig, axes = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0,
                        hspace=0.02, wspace=0.02)

    for idx, (protein, ax) in enumerate(zip(PROTEINS, axes.flatten())):
        img        = images[protein]
        label_info = label_infos[protein]

        ax.imshow(img)
        ax.set_axis_off()
        ax.set_aspect('equal')

        # Panel letter
        ax.text(0.03, 0.97, 'ABCD'[idx],
                transform=ax.transAxes,
                fontsize=10, fontweight='bold',
                va='top', ha='left', color='black',
                path_effects=[pe.withStroke(linewidth=2, foreground='white')])

        # Protein name
        ax.text(0.50, 0.97, protein,
                transform=ax.transAxes,
                fontsize=8, fontweight='bold',
                va='top', ha='center', color='#222222',
                path_effects=[pe.withStroke(linewidth=1.5, foreground='white')])

        # Domain labels with leader lines
        for dom, info in label_info.items():
            dpx, dpy = info['domain_px']
            lpx, lpy = info['label_px']
            color    = info['color']
            display  = SHORT_NAMES.get(dom, dom)

            # Clamp label positions to image bounds
            lpx = np.clip(lpx, 20, RENDER_W - 20)
            lpy = np.clip(lpy, 20, RENDER_H - 20)

            # Convert image pixels → axes fraction
            ax_dom = ( dpx / RENDER_W,  1.0 - dpy / RENDER_H)
            ax_lbl = ( lpx / RENDER_W,  1.0 - lpy / RENDER_H)

            ax.annotate(
                display,
                xy=ax_dom, xycoords='axes fraction',
                xytext=ax_lbl, textcoords='axes fraction',
                fontsize=5.5, fontweight='bold', color=color,
                ha='center', va='center',
                arrowprops=dict(
                    arrowstyle='-',
                    color=color, lw=0.8,
                    shrinkA=0, shrinkB=3,
                ),
                bbox=dict(
                    boxstyle='round,pad=0.2',
                    fc='white', ec=color,
                    lw=0.6, alpha=0.88,
                ),
            )

    out_path = os.path.join(OUT_DIR, 'structure_panel.png')
    fig.savefig(out_path, dpi=300, bbox_inches='tight',
                facecolor='white', edgecolor='none')
    plt.close(fig)
    print(f'Saved → {out_path}')
    return out_path


# ── Entry point ────────────────────────────────────────────────────────────────
if __name__ == '__main__':
    print('Loading domain definitions...')
    domains_df = pd.read_csv(DOM_CSV).drop_duplicates(subset=['name', 'assay_source'])

    images, label_infos = {}, {}
    for protein in PROTEINS:
        print(f'Rendering {protein}...')
        img, linfo = render_protein(protein, domains_df)
        images[protein]      = img
        label_infos[protein] = linfo
        print(f'  {len(linfo)} label positions detected.')

    print('Composing panel...')
    make_panel(images, label_infos)
    print('Done.')
