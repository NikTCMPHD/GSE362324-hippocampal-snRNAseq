"""Colour-only variants of the approved Figure 1, 2 and 3 layouts."""
import argparse
import numpy as np
from matplotlib.colors import to_rgb, to_hex, LinearSegmentedColormap
from matplotlib.patches import Ellipse
import make_figures as src
import layout_figure_series as series
import layout_figure_3 as third

PALETTES = {
    'A': dict(name='深蓝与朱橙', main='#204D79', contrast='#D45B2A', accent='#007F79',
              cells=['#B94739', '#20998F', '#265687', '#E4A447']),
    'B': dict(name='松绿与莓红', main='#0B534E', contrast='#D44F7C', accent='#AB720B',
              cells=['#D44F7C', '#52B6AD', '#0B534E', '#CA8B24']),
    'C': dict(name='靛紫与琥珀', main='#58418A', contrast='#BC720B', accent='#197FAD',
              cells=['#B03C68', '#309BB6', '#58418A', '#D49731']),
}
OTHER='#CAD1D8'

OUT = src.OUTPUT / 'theme_comparison'
BUILDERS = {1:series.one, 2:series.two, 3:third.layout}


def tint(value,amount):
    return to_hex(np.array(to_rgb(value))*amount+1-amount)


def select(p):
    src.DISCOVERY_CONTROL = series.NAVY = p['main']
    src.DISCOVERY_CUMS = series.RUST = p['contrast']
    src.DISCOVERY_ACCENT = series.BLUE = p['accent']


def handle(ax, item, value):
    h=ax.get_legend().legendHandles[item]
    # Legacy Matplotlib stores the marker separately from its line.
    for symbol in (h, getattr(h, '_legmarker', h)):
        symbol.set_color(value)
        symbol.set_markerfacecolor(value)
        symbol.set_markeredgecolor(value)


def change_scale(artist, colors):
    bar=artist.colorbar
    labels=[t.get_text() for t in bar.ax.get_yticklabels()]
    cmap=LinearSegmentedColormap.from_list('theme_ramp',colors)
    artist.set_cmap(cmap)
    bar.solids.set_cmap(cmap)
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor('face')
    bar.solids.set_linewidth(.16)
    if any(labels):
        bar.ax.set_yticklabels(labels)


def study(fig,p):
    # Keep the original workflow drawings and exact embedding coordinates.
    for ax in fig.axes[4:7]:
        for series_item,color in zip(ax.collections,[OTHER]+p['cells']):
            series_item.set_facecolor(color)
            series_item.set_edgecolor(color)
        for i,v in enumerate(p['cells']+[OTHER]):
            handle(ax,i,v)
    primary=p['main']
    markers,counts=fig.axes[7:9]
    outline=tint(primary,.87)
    change_scale(markers.collections[0],[tint(primary,.10),tint(primary,.70),primary])
    markers.collections[0].set_edgecolor(outline)
    for h in list(markers.collections[1:])+list(markers.legend_.legendHandles):
        h.set_facecolor(tint(primary,.32))
        h.set_edgecolor(outline)
    change_scale(counts.collections[0],[tint(primary,.025),tint(primary,.26),tint(primary,.57)])


def enrichment(fig,p):
    # Peak markers and running curves use the same direction colour.
    # The last three panels use one consistent colour for the 155-gene estimate.
    for stem in fig.axes[5].collections[::2]:
        stem.set_color(tint(p['contrast'],.70))
    for ax in fig.axes[7:9]:
        for item in ax.collections:
            if hasattr(item,'get_segments'):
                item.set_color(p['main'])
            else:
                item.set_facecolor(p['main'])
        handle(ax,0,p['main'])
        handle(ax,1,p['main'])
    comparison=fig.axes[9]
    for item in comparison.collections[:8]:
        item.set_color(p['main'])
    handle(comparison,0,p['main'])


def module(fig,p):
    venn=fig.axes[0]
    primary,second,accent=[p[k] for k in ('main','contrast','accent')]
    for ell,col in zip(venn.patches,[primary,second]):
        ell.set_alpha(1.)
        ell.set_facecolor(tint(col,.26))
        ell.set_edgecolor(tint(col,.78))
        ell.set_zorder(1)
    # Use the two source ellipses as clip geometry, so only the overlap is accented.
    left,right=venn.patches
    lens=Ellipse(left.center,left.width,left.height,transform=venn.transAxes,
                 facecolor=tint(accent,.46),edgecolor='none',zorder=1.1)
    venn.add_patch(lens)
    lens.set_clip_path(right)
    for ell,col in zip([left,right],[primary,second]):
        edge=Ellipse(ell.center,ell.width,ell.height,transform=venn.transAxes,facecolor='none',
                     linewidth=.70,edgecolor=tint(col,.78),zorder=1.2,clip_on=False)
        venn.add_patch(edge)
    for h,col in zip(venn.legend_.legendHandles,[left.get_facecolor(),right.get_facecolor(),lens.get_facecolor()]):
        h.set_facecolor(col)
        h.set_edgecolor('none')
    change_scale(fig.axes[1].collections[0],[tint(second,.028),tint(second,.38),tint(second,.81)])
    for patch in fig.axes[3].patches:
        patch.set_facecolor(tint(primary,.055))


def create(code,n):
    p=PALETTES[code]
    select(p)
    fig=BUILDERS[n]()
    (study,enrichment,module)[n-1](fig,p)
    fig.set_dpi(200)
    fig.canvas.draw()
    for ax in fig.axes:
        if ax.legend_:
            assert ax.legend_._ncol==1
            bbox=ax.legend_.get_window_extent(fig.canvas.get_renderer())
            assert ax.bbox.x1 < bbox.x0 and bbox.x1 < fig.bbox.x1
    return fig


def export(code,n):
    fig=create(code,n)
    stem=OUT/code/('Figure_'+str(n))
    src.save_figure(fig,n,submission_stem=stem)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('schemes',nargs='*')
    args=parser.parse_args()
    src.check_inputs()
    for code in args.schemes or PALETTES:
        for n in BUILDERS:
            export(code,n)
            print('Saved',code,n,flush=True)
