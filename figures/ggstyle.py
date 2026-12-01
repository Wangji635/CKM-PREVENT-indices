"""ggplot2 theme_bw() emulation for matplotlib + ggsci Lancet palette.

theme_bw: white panel, grey20 panel border, grey92 major grid, grey30 axis text,
grey85 facet strips with grey20 border; legends without key background.
ggsci::pal_lancet("lanonc"): #00468B #ED0000 #42B540 #0099B4 #925E9F #FDAF91 #AD002A #ADB6B6
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

LANCET = ["#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F", "#FDAF91", "#AD002A", "#ADB6B6"]
NAVY, RED, GREEN, TEAL, PURPLE, SALMON, CRIMSON, LGREY = LANCET
GREY20, GREY30, GREY50, GREY85, GREY92 = "#333333", "#4D4D4D", "#7F7F7F", "#D9D9D9", "#EBEBEB"

# semantic mapping used across all figures
C_IR, C_LIP, C_KID = RED, NAVY, GREEN            # index axes
C_US, C_CN = NAVY, RED                           # NHANES / CHARLS
C_CVD, C_ACM = RED, NAVY                         # outcomes


def apply():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
        "axes.labelcolor": "black", "text.color": "black",
        "axes.facecolor": "white", "figure.facecolor": "white",
        "axes.edgecolor": GREY20, "axes.linewidth": 0.6,
        "axes.spines.top": True, "axes.spines.right": True,
        "axes.grid": True, "axes.axisbelow": True,
        "grid.color": GREY92, "grid.linewidth": 0.6, "grid.linestyle": "-",
        "xtick.color": GREY20, "ytick.color": GREY20,
        "xtick.labelcolor": GREY30, "ytick.labelcolor": GREY30,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "xtick.major.size": 2.75, "ytick.major.size": 2.75,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "legend.fontsize": 8, "legend.handlelength": 1.8,
        "lines.linewidth": 1.0, "lines.solid_capstyle": "butt",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 300,
    })


_STRIPS = []   # (fig, ax, side)


def strip(ax, text, side="top", fontsize=8, letter=None):
    """Facet strip (grey85 fill, grey20 border). Uses the axes title as text so layout engines reserve space."""
    if side == "top":
        ax.set_title(text, fontsize=fontsize, color="#1A1A1A", pad=4.5, loc="center")
    else:  # right strip, vertical text
        ax.text(1.0, 0.5, text, transform=ax.transAxes, rotation=-90, ha="left", va="center",
                fontsize=fontsize, color="#1A1A1A", gid="rstrip")
    if letter:
        ax.text(0, 1, letter, transform=ax.transAxes, ha="right", va="bottom", fontsize=10, fontweight="bold",
                gid="letter")
    _STRIPS.append((ax.figure, ax, side))


def _draw_strips(fig):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for f, ax, side in [s for s in _STRIPS if s[0] is fig]:
        bb = ax.get_window_extent(r)
        pt = fig.dpi / 72
        if side == "top":
            tb = ax.title.get_window_extent(r)
            y0, y1 = bb.y1, tb.y1 + 3.0 * pt
            # move the letter (if any) so it sits left of the strip, vertically centred
            for t in ax.texts:
                if t.get_gid() == "letter":
                    t.set_position((0, 1)); t.set_va("center")
                    t.set_transform(ax.transAxes + matplotlib.transforms.ScaledTranslation(
                        -4 / 72, ((y1 - y0) / 2) / fig.dpi, fig.dpi_scale_trans))
            (x0f, y0f), (x1f, y1f) = inv.transform([(bb.x0, y0), (bb.x1, y1)])
        else:
            t = [t for t in ax.texts if t.get_gid() == "rstrip"][0]
            w = t.get_window_extent(r).width + 6 * pt
            t.set_transform(ax.transAxes + matplotlib.transforms.ScaledTranslation(3 / 72, 0, fig.dpi_scale_trans))
            (x0f, y0f), (x1f, y1f) = inv.transform([(bb.x1, bb.y0), (bb.x1 + w, bb.y1)])
        fig.add_artist(Rectangle((x0f, y0f), x1f - x0f, y1f - y0f, transform=fig.transFigure,
                                 fc=GREY85, ec=GREY20, lw=0.6, zorder=-1))


QA_SCRIPTS = os.environ.get("NATURE_FIGURE_SCRIPTS", "")   # optional: nature-figure audit scripts folder


def text_collisions(fig, tol=0.5):
    """Pairwise overlap of rendered text boxes (substitute for the PyMuPDF collision audit)."""
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    items = []
    hidden = set()   # tick labels outside the view interval are not drawn
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            drawn = {id(l) for tk in axis._update_ticks() for l in (tk.label1, tk.label2)}
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                for l in (tk.label1, tk.label2):
                    if id(l) not in drawn:
                        hidden.add(id(l))
    for t in fig.findobj(matplotlib.text.Text):
        if id(t) in hidden or not t.get_visible() or not t.get_text().strip():
            continue
        try:
            bb = t.get_window_extent(r)
        except Exception:
            continue
        if bb.width > 0 and bb.height > 0:
            items.append((t.get_text().replace("\n", " ")[:40], bb))
    hits = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            a, b = items[i][1], items[j][1]
            ox = min(a.x1, b.x1) - max(a.x0, b.x0); oy = min(a.y1, b.y1) - max(a.y0, b.y0)
            if ox > tol and oy > tol:
                hits.append((items[i][0], items[j][0]))
    return hits


def save(fig, out, name, align=False, exemptions=()):
    _draw_strips(fig)
    hits = text_collisions(fig)
    print(f"[QA] {name}: text-text overlaps = {len(hits)}", hits[:6])
    if align and QA_SCRIPTS and os.path.isdir(QA_SCRIPTS):
        import sys
        sys.path.insert(0, QA_SCRIPTS)
        from audit_panel_alignment import require_matplotlib_panel_alignment
        rep = require_matplotlib_panel_alignment(fig, exemptions=exemptions, json_out=os.path.join(out, name + "_alignment.json"))
        print(f"[QA] {name}: panel alignment verdict = {rep.get('verdict', rep.get('status'))}")
    base = os.path.join(out, name)
    fig.savefig(base + ".png", dpi=300, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(base + ".pdf", bbox_inches="tight", pad_inches=0.04)
    fig.savefig(base + ".svg", bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)


def panel_title(ax, text, size=9):
    """patchwork-style tag + title, left aligned."""
    ax.set_title(text, loc="left", fontsize=size, fontweight="bold", pad=5)
