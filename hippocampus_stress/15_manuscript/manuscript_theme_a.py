"""Build the complete PDF/Arial figure series in palette A.

Figures 4 and 5 compare treatment effects with reference estimates. S1–S4
show annotation, sensitivity and cohort checks. S5 is a schematic with
quantitative panels assessing stability across the same animals. Keep the
original 183 mm layouts, statistics and independent right-hand keys.
"""
import argparse
import shutil
from pathlib import Path
import numpy as np
import make_figures as src
import make_supplementary_figures as sup
import layout_figure_series as layout
import figure_theme_comparison as themes
from panel_s5_workflow import diagram
from matplotlib.colors import LinearSegmentedColormap, to_hex
from matplotlib.transforms import Bbox

OUT = src.OUTPUT / 'manuscript_A'
ADDITIONAL = ('4','5','S1','S2','S3','S4','S5')
P = themes.PALETTES['A']
navy, orange, teal = (P[k] for k in ('main','contrast','accent'))
tint = themes.tint
ref = tint(navy, .37)
match = [tint(navy,.14), tint(orange,.24)]


def configure():
    themes.select(P)
    sup.CTRL = sup.BLUE = navy
    sup.STRESS = sup.GOLD = orange
    sup.STIM = teal
    sup.REGION_COLORS = [navy, teal, orange]
    sup.REFERENCE = ref
    sup.PALE = tint(navy, .05)
    src.DIVERGING = LinearSegmentedColormap.from_list('signed_change', [navy,'#F8FAFB',orange])


def color_key(ax, i, color, hollow=False):
    item = ax.legend_.legendHandles[i]
    if hasattr(item, 'set_markerfacecolor'):
        themes.handle(ax, i, color)
        if hollow:
            for symbol in (item,getattr(item,'_legmarker',item)):
                symbol.set_markerfacecolor('white')
    else:
        item.set_facecolor(color)


def shading(ax, values):
    img = ax.images[0]
    cmap = LinearSegmentedColormap.from_list('matrix',values)
    cmap.set_bad('#DFE3E7')
    bar = img.colorbar
    ticks = bar.ax.get_yticks().copy()
    img.set_cmap(cmap)
    bar.solids.set_cmap(cmap)
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor('face')
    # Let adjacent segments meet in viewers that antialias narrow PDF paths.
    bar.solids.set_linewidth(.50)
    assert np.allclose(ticks,bar.ax.get_yticks())


def update(k,fig):
    if k=='4':
        b,c,d,e,scale,f,g = fig.axes[4:]
        for ax in (b,c):
            ax.lines[0].set_color(navy)
            ax.lines[0].set_markerfacecolor(navy)
            ax.lines[0].set_markeredgecolor(navy)
            for scat in ax.collections[:2]:
                scat.set_edgecolor(navy)
            color_key(ax,0,navy)
            color_key(ax,1,navy,True)
        # TMM is the primary fit, upper-quartile is a sensitivity analysis.
        for i in (0,2):
            f.collections[i].set_color(navy)
            f.collections[i+1].set_facecolor(navy)
        color_key(f,0,navy)
        for i in (1,5):
            g.collections[i].set_color(ref)
    if k=='5':
        e=fig.axes[7]
        for rect in e.patches:
            rect.set_facecolor(ref)
    if k in ('S1','S5'):
        shading(fig.axes[0 if k=='S1' else 2],
                [tint(navy,.025),tint(navy,.26),tint(navy,.57)])
    if k=='S2':
        a,b,c=fig.axes[:3]
        shading(a,[tint(navy,.52),'#FAFBFC',tint(orange,.56)])
        # Use the same astrocyte hue as in Fig. 1b for the white on-bar label.
        b.patches[0].set_facecolor(P['cells'][0])
        color_key(b,0,P['cells'][0])
    if k=='S3':
        a,b,c,d=fig.axes
        for ax in (a,b,c):
            ax.lines[0].set_color(teal)
            color_key(ax,len(ax.legend_.legendHandles)-1,teal)
        for cell in d.patches:
            old = to_hex(cell.get_facecolor()).upper()
            cell.set_facecolor(match[['#DCE8EC','#F3E7D2'].index(old)])
        for i,col in enumerate(match):
            color_key(d,i,col)
    if k=='S4':
        d=fig.axes[3]
        groups={'Control':tint(navy,.15),'Stress':tint(orange,.22),
                'Stress + FLX':tint(teal,.29),'FLX':tint(src.MUTED,.105)}
        for text,patch in zip(d.texts[:8],d.patches):
            patch.set_facecolor(groups[text.get_text()])
        for i,text in enumerate(d.legend_.texts):
            color_key(d,i,groups[text.get_text()])
    if k=='S5':
        diagram(fig,P)
    return fig


def verify_keys(fig):
    fig.set_dpi(200)
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    assert not fig.legends
    for ax in fig.axes:
        if ax.legend_:
            rect=ax.legend_.get_window_extent(renderer)
            assert ax.legend_._ncol==1 and ax.bbox.x1 < rect.x0 < rect.x1 < fig.bbox.x1
            assert 0 < rect.y0 < rect.y1 < fig.bbox.y1
    for t in fig.texts:
        b=t.get_window_extent(renderer)
        assert b.x0>=0 and b.y0>=0 and b.x1<=fig.bbox.x1 and b.y1<=fig.bbox.y1, t.get_text()


def build(k):
    configure()
    return update(k,layout.BUILDERS[k]())


def export_schematic():
    fig=build('S5')
    for ax in list(fig.axes[1:]):
        ax.remove()
    for t in fig.texts:
        if t.get_gid() in ('panel-b','panel-c','panel-d') or t.get_text()=='Percentile':
            t.set_visible(False)
    bounds=Bbox.from_extents(0,(layout.height(fig)-39.75)/25.4,183./25.4,fig.get_figheight())
    for ext in ('pdf','svg','png'):
        file=OUT/('Panel_S5a.'+ext)
        fig.savefig(str(file),bbox_inches=bounds,dpi=225 if ext=='png' else 600)
        if ext=='svg':
            file.write_bytes(file.read_bytes().replace(
                b'font-family:Arial;font-size:12px;font-style:normal;font-weight:900;',
                b"font-family:'Arial Black';font-size:12px;font-style:normal;font-weight:normal;"))
    src.plt.close(fig)


def export(k):
    OUT.mkdir(parents=True,exist_ok=True)
    if k in ('1','2','3'):
        stem=themes.OUT/'A'/('Figure_'+k)
        suffixes=['.pdf','.svg','.png','.tiff','_preview.png']
        if not all(Path(str(stem)+s).is_file() for s in suffixes):
            themes.export('A',int(k))
        for s in suffixes:
            file=Path(str(stem)+s)
            shutil.copyfile(file,OUT/file.name)
    else:
        fig=build(k)
        verify_keys(fig)
        src.save_figure(fig,int(k[-1]),submission_stem=OUT/('Figure_'+k))
        if k=='S5':
            export_schematic()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('figures',nargs='*')
    args=parser.parse_args()
    src.check_inputs()
    for code in args.figures or ('1','2','3')+ADDITIONAL:
        export(code)
        print('Saved Figure '+code,flush=True)
