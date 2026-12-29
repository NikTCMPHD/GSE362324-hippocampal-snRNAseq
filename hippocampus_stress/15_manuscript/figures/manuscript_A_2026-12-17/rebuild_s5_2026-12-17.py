"""Rebuild S5 with matching criteria in the caption only (17 December 2026)."""
from pathlib import Path
import sys
import numpy as np
from matplotlib.transforms import Bbox
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import manuscript_theme_a as theme
import make_figures as src

def generate():
    src.check_inputs()
    out = Path(__file__).resolve().parent
    fig = theme.build("S5")
    note, = [t for t in fig.texts if t.get_text().startswith("Reference genes were matched for")]
    note.remove()
    ax = fig.axes[0]
    rules = [l for l in ax.lines if np.allclose(l.get_ydata(),35.22)]
    assert len(rules)==2
    for rule in rules:
        rule.remove()
    theme.verify_keys(fig)
    for a in fig.axes[1:]:
        a.set_visible(False)
    labels = [t for t in fig.texts if t.get_gid() in ('panel-b','panel-c','panel-d') or t.get_text()=='Percentile']
    for t in labels: t.set_visible(False)
    height=theme.layout.height(fig)
    box=Bbox.from_extents(0,(height-33.7)/25.4,183/25.4,height/25.4)
    for ext in ['svg','png','pdf']:
        path = out/('Panel_S5a_2026-12-17.'+ext)
        fig.savefig(str(path),bbox_inches=box,dpi=225 if ext=='png' else 600)
        if ext=='svg':
            path.write_bytes(path.read_bytes().replace(
                b'font-family:Arial;font-size:12px;font-style:normal;font-weight:900;',
                b"font-family:'Arial Black';font-size:12px;font-style:normal;font-weight:normal;"))
    for a in fig.axes[1:]: a.set_visible(True)
    for t in labels: t.set_visible(True)
    src.save_figure(fig,5,submission_stem=out/'Figure_S5_2026-12-17')

if __name__=='__main__':generate()
