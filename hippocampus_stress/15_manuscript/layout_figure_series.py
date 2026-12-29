"""Aligned manuscript panels, drawn directly from the original analysis tables."""
import argparse
from pathlib import Path

import make_figures as src
import make_supplementary_figures as sup
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import to_hex

OUT = src.OUTPUT / 'right_legends'
NAVY, RUST, BLUE, GREY = src.DISCOVERY_CONTROL, src.DISCOVERY_CUMS, src.DISCOVERY_ACCENT, src.MUTED
REGULAR, PANEL = src.publication_fonts()
WIDTH = 183.


def height(fig):
    return fig.get_figheight() * 25.4


def rect(fig, x, y, r, b):
    h = height(fig)
    return [x/WIDTH, 1-b/h, (r-x)/WIDTH, (b-y)/h]


def place(ax, x, y, r, b):
    ax.set_position(rect(ax.figure, x, y, r, b))


def tags(fig, **coords):
    for t in fig.texts:
        if t.get_gid() == 'panel-'+t.get_text():
            x, y = coords[t.get_text()]
            t.set_position((x/WIDTH, 1-y/height(fig)))


def text(fig, x, y, label, size=7.5, ha='center'):
    return fig.text(x/WIDTH, 1-y/height(fig), label, ha=ha, va='center', color='black',
                    fontproperties=REGULAR, fontsize=size, linespacing=1.08)


def dot(label, color, marker='o', size=4.2, hollow=False):
    return Line2D([], [], marker=marker, markersize=size, markerfacecolor='white' if hollow else color,
                  markeredgecolor=color, markeredgewidth=.65 if hollow else 0, linestyle='none', label=label)


def line(label, color, dash='-', lw=1.05, symbol=None):
    return Line2D([], [], color=color, lw=lw, linestyle=dash, marker=symbol, markersize=3.6, label=label)


def patch(label, color):
    return Patch(facecolor=color, edgecolor='none', label=label)


def key(ax, x, handles, size=7.5, gap=.72, y=None, width=1.05):
    fig = ax.figure
    bounds = ax.get_position()
    if y is None:
        y = height(fig) * (1 - (bounds.y0+bounds.y1)/2)
    leg = ax.legend(handles=handles, loc='center left', bbox_to_anchor=(x/WIDTH, 1-y/height(fig)),
                    bbox_transform=fig.transFigure, ncol=1, borderaxespad=0, borderpad=0,
                    frameon=False, handlelength=width, handletextpad=.42, labelspacing=gap)
    for t in leg.get_texts():
        t.set_fontproperties(REGULAR)
        t.set_fontsize(size)
        t.set_linespacing(1.06)
        t.set_color('black')
    return leg


def start(fig):
    for old in list(fig.legends):
        old.remove()
    for ax in fig.axes:
        if ax.get_legend() is not None:
            ax.get_legend().remove()
    return fig


def cbar(ax, mapper, x, y, bottom, ticks, title, labels=None):
    fig = ax.figure
    cb = fig.colorbar(mapper, cax=fig.add_axes(rect(fig, x, y, x+2.3, bottom)), ticks=ticks)
    cb.outline.set_linewidth(.75)
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor('face')
    cb.solids.set_linewidth(.15)
    cb.ax.tick_params(width=.75, length=2, pad=2)
    if labels:
        cb.ax.set_yticklabels(labels)
    for t in cb.ax.get_yticklabels():
        t.set_fontproperties(REGULAR)
        t.set_color('black')
    if title:
        text(fig, x-1, y-3.8, title, ha='left')
    return cb


def col(ax, xpos, items=None):
    """Position the numeric annotation column in the gap before the key."""
    x0, _, w, _ = ax.get_position().bounds
    for t in ax.texts if items is None else items:
        t.set_x((xpos/WIDTH-x0)/w)
        t.set_ha('center')


def batches():
    return [dot('Control', NAVY), dot('CUMS', RUST), dot('Batch 1', GREY), dot('Batch 2', GREY, 's')]


def one():
    fig = start(src.figure_1())
    pooled, ctrl, cums, markers, oldbar, sizes, share, genes, umis = fig.axes[4:]
    tags(fig, a=(3,3), b=(3,23), c=(63,23), d=(3,64), e=(3,106), f=(105,106))
    # Exact same aspect, coordinate bounds, and scale in the three embeddings.
    for t in list(pooled.texts):
        t.remove()
    for ax, x, label in zip([pooled, ctrl, cums], [9,69,129], ['All nuclei', 'Control', 'CUMS']):
        place(ax, x, 27, x+30.5, 57)
        ax.set_xlabel('UMAP 1', fontproperties=REGULAR, color='black')
        ax.set_ylabel('UMAP 2', fontproperties=REGULAR, color='black')
        text(fig, x+15.25, 24.2, label)
        labels = ['Astrocytes', 'Mature OLs', 'Excitatory\nneurons', 'Unresolved\nneurons', 'Other nuclei']
        colors = [to_hex(ax.collections[k].get_facecolors()[0]) for k in (1,2,3,4,0)]
        key(ax, x+32.5, [dot(s, color) for s, color in zip(labels, colors)], size=7.1, gap=.65)
    for t in list(fig.texts):
        if t.get_text() in ('Mean log-normalized expression', 'Nuclei expressing marker', 'Mouse ID (batch) and total nuclei'):
            t.remove()
    markers.collections[0].colorbar.remove()
    sizes.remove()
    place(markers, 23, 66, 151, 92.5)
    for t in markers.get_xticklabels():
        t.set_rotation(40)
        t.set_ha('right')
        t.set_rotation_mode('anchor')
        t.set_fontsize(7.3)
    dots = markers.collections[0]
    text(fig, 155, 68, 'Mean log-normalized\nexpression', 7.15, ha='left')
    cbar(markers, dots, 156.2, 72.5, 82, [0, dots.norm.vmax], '', ['0', '{:.1f}'.format(dots.norm.vmax)])
    text(fig, 155, 87.5, 'Nuclei expressing\nmarker', 7.15, ha='left')
    handles = [markers.scatter([], [], s=38*p/100, c='#B6C4D1', edgecolors='#455565',
                               linewidths=.32, label=str(p)+'%') for p in (25,100)]
    key(markers, 155.7, handles, y=95.4, gap=.83)
    place(share, 23, 113, 89.5, 137)
    share.set_xlabel('Mouse ID (batch) and total nuclei', fontproperties=REGULAR, color='black', labelpad=5)
    for t in share.get_xticklabels():
        t.set_fontsize(7.0)
    cbar(share, share.collections[0], 93., 115.5, 135, [0, 20, share.collections[0].norm.vmax], 'Share (%)')
    for ax, y, label in [(genes, 108.5, 'Genes per\nnucleus'), (umis, 131., 'UMIs per\nnucleus')]:
        place(ax, 122., y, 161., y+15.)
        ax.set_ylabel(label, fontproperties=REGULAR, color='black')
        key(ax, 165, batches(), size=7.1, gap=.46)
    return fig


def camera_plot(ax):
    """The marker position is Holm P, its shape encodes CAMERA direction."""
    data = src.read('07_protein_folding_scope/data/protein_folding_camera.tsv').set_index('lineage').loc[src.GROUPS]
    values = data.holm_p_four_lineages.values
    assert data.Direction.eq('Up').all()
    assert [src.p_text(p) for p in values] == [t.get_text() for t in ax.texts[5::3]]
    ax.clear()
    ax.set_axis_on()
    src.categorical_y_axis(ax)
    src.y_labels(ax, src.SHORT_CELL_NAMES)
    ax.spines['bottom'].set_linewidth(.75)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_xlim(0,.052)
    ax.set_xticks([0,.025,.05])
    ax.set_xticklabels(['0','0.025','0.050'])
    ax.tick_params(width=.75)
    ax.set_xlabel('CAMERA (Holm P)', fontproperties=REGULAR, color='black')
    for t in ax.get_xticklabels()+ax.get_yticklabels():
        t.set_fontproperties(REGULAR)
        t.set_color('black')
    ax.axvline(.05, lw=.75, color=GREY, linestyle='--')
    for i,p in enumerate(values):
        ax.hlines(i, 0, p, lw=1., color='#D6A589')
        ax.scatter(p, i, c=RUST, marker='^', s=25, lw=0, zorder=3)
        ax.annotate(src.p_text(p), (p,i), xytext=(3.8,0), textcoords='offset points',
                    ha='left', va='center', fontproperties=REGULAR, fontsize=6.5, color='black')
    key(ax, 64.8, [dot('Up',RUST,'^',5),line('P = 0.05',GREY,'--',.75)], size=7.2)


def two():
    fig = start(src.figure_2())
    a,b1,b2,b3,b4,c,d,e,f,g = fig.axes
    tags(fig, a=(3,3), b=(81,3), c=(3,45), d=(3,87), e=(91,87), f=(3,127), g=(91,127))
    for t in list(fig.texts):
        if t.get_text()=='Gene rank (%)':
            t.remove()
    place(a, 28, 10, 62.5, 35.4)
    key(a, 64.8, [dot('Astrocytes',NAVY),dot('Mature OLs',NAVY,'D'),
                dot('Open if\nFDR ≥ 0.05',NAVY,hollow=True)], size=7, gap=.95)
    for j, ax in enumerate([b1,b2,b3,b4]):
        x=93.5 + (j%2)*50.
        y=13. + (j//2)*41.
        place(ax, x, y, x+25., y+(22.4 if j<2 else 24.5))
        t=ax.texts[0]
        label=ax.get_xlabel()
        values=t.get_text().replace('\n','   ')
        t.remove()
        text(fig, x+14, y-7.6, label)
        text(fig, x+14, y-3.7, values, 6.95)
        ax.set_ylabel('Running ES',fontproperties=REGULAR,color='black')
        ax.set_xlabel('Gene rank (%)',fontproperties=REGULAR,color='black')
        key(ax, x+26.4, [line('ES',RUST),dot('Peak',RUST,size=3.5),dot('Hits',NAVY,'|',5,True)],
            size=6.9, width=.95)
    place(c, 28, 51, 62.5, 78.5)
    camera_plot(c)
    place(d, 28, 94, 73., 118)
    # Only spread points along the categorical axis.
    for i in range(0, len(d.collections), 4):
        *points,mean=d.collections[i:i+4]
        seg,=mean.get_segments()
        center=seg[:,0].mean()
        for p,shift in zip(points,[-.12,0,.12]):
            pt=p.get_offsets().copy()
            pt[:,0]=center+shift
            p.set_offsets(pt)
        seg[:,0]=[center-.16,center+.16]
        mean.set_segments([seg])
    key(d, 76., batches(), size=7.1)
    place(e, 118, 94, 149., 118)
    col(e,155.8)
    key(e, 163, [dot('Estimate',RUST), line('95% CI',RUST)], size=7.2)
    place(f, 28, 133.5, 59., 153.)
    col(f,66)
    key(f, 73, [dot('Full cohort',RUST),line('Refit range',RUST)],size=7.1)
    place(g, 118, 133.5, 155., 153.)
    key(g, 158., [dot('155 genes',RUST),dot('149 commonly\ndetected genes',BLUE,'D')],size=7.2)
    return fig


def four():
    fig=start(src.figure_4())
    b,c,d,e,scale,f,g=fig.axes[4:]
    tags(fig,a=(3,3),b=(3,27),c=(98,27),d=(3,79),e=(98,79),f=(3,128),g=(98,128))
    for ax,x,right,kx in [(b,25,70.,75.),(c,115,160,163)]:
        place(ax,x,32.,right,67.)
        for points in ax.collections:
            offsets=points.get_offsets().copy()
            center=round(offsets[0,0])
            side=np.sign(offsets[0,0]-center)
            offsets[:,0]=center+side*np.array([.119,.169,.219])
            points.set_offsets(offsets)
            points.set_sizes([12.5])
            points.set_facecolors('white')
        ax.set_ylabel(b.get_ylabel(),fontproperties=REGULAR,color='black')
        key(ax,kx,[dot('Wild type\nmean',BLUE),dot('Wild type\nreplicate',BLUE,hollow=True),
                   dot('PERK KO\nmean',RUST,'^'),dot('PERK KO\nreplicate',RUST,'^',hollow=True)],gap=.78)
    place(d,25,85,60,115)
    col(d,69)
    key(d,79.5,[dot('Pathway',NAVY),dot('Module',RUST),line('95% CI',GREY)],size=7.2)
    place(e,115,84,160,122.5)
    place(scale,165.,90,167.3,119.)
    scale.set_title(scale.get_title(loc='left'),loc='left',pad=8,fontsize=7.5,color='black')
    scale.collections[0].set_edgecolor('face')
    scale.collections[0].set_linewidth(.16)
    place(f,25,135,48.,158.)
    col(f,56.,f.texts[:3])
    col(f,70.,f.texts[3:])
    key(f,79.5,[dot('TMM with\n95% CI',RUST),dot('Upper-\nquartile\nestimate',BLUE,'D')],size=7.3)
    place(g,115,135,160.,158.)
    key(g,163.,[dot('Median',NAVY),line('Range',GREY,'-',.7),line('Central 95%',sup.REFERENCE,'-',3),
                dot('Shared 15',BLUE,'D')],size=7.1,gap=.73)
    return fig


def five():
    fig=start(src.figure_5())
    b,c,d,e,f,g=fig.axes[4:]
    tags(fig,a=(3,3),b=(3,28),c=(95,28),d=(3,78),e=(95,78),f=(3,127),g=(95,127))
    for ax,x,kx in [(b,26,77.),(c,111.,162.)]:
        place(ax,x,38.,x+49.,67.)
        key(ax,kx,[dot('Control',NAVY),dot('CUS + sham',RUST,'^'),dot('CUS + ECS',BLUE,'D'),
                   line('Mean',GREY,'-',1.2)],size=7.1)
    for i,t in enumerate(c.texts):
        t.set_x(i+.5+(-.20 if i==0 else .20))
        t.set_fontsize(7.2)
    place(d,26,85,59.5,115)
    col(d,67.5)
    key(d,77,[dot('Stress',RUST),dot('ECS',BLUE),line('95% CI',GREY)],size=7.15)
    place(e,111,85,160.,115.)
    key(e,162,[patch('Matched\nsets',sup.REFERENCE),line('Shared 15',BLUE)],size=7.15)
    place(f,26,134,75,161.5)
    key(f,77,[dot('Sham\n(n = 2)',NAVY),dot('Acute ECS\n(n = 2)',BLUE,'D'),line('Mean',GREY,'-',1.2)],size=7.15)
    place(g,111,134,146.,161.5)
    col(g,154.)
    key(g,162.,[dot('Estimate',BLUE),line('95% CI',BLUE)],size=7.2)
    return fig


def s1():
    fig = start(src.format_main_figure(sup.s1_atlas()))
    a,b,c,d=fig.axes
    tags(fig,a=(3,3),b=(97,3),c=(3,71),d=(97,71))
    place(a,22.,12.,83.5,55.)
    for t in a.get_xticklabels():
        t.set_fontsize(7.1)
    cbar(a, a.images[0], 86.5, 18.5, 51, [0,50,100], 'Share (%)')
    place(b,118.,12.,159.,55.)
    place(c,22.,78.,59.5,127.)
    col(c,67.)
    key(c,76,[dot('Glutamatergic\nneurons',RUST),dot('Other\npopulations',NAVY),line('95% CI',GREY)],size=7.05)
    place(d,118.,78.,159.,127.)
    for ax in (b,d):
        items=[(dot if ax is b else lambda label,clr,m: line(label,clr,symbol=m))(sup.ATLAS[name],clr,m)
               for name,clr,m in zip(sup.REGIONS,sup.REGION_COLORS,'os^')]
        key(ax,162.,items,size=7.1,gap=1.02)
    return fig


def s2():
    fig=start(src.format_main_figure(sup.s2_deletion()))
    a,oldbar,b,c=fig.axes
    tags(fig,a=(3,3),b=(96,3),c=(96,76))
    a.images[0].colorbar.remove()
    place(a,19,12,81.5,122.5)
    cbar(a,a.images[0],84.5,31,102,[80,90,100,110,120],'')
    text(fig,83.1,25.,'Effect\nretained (%)',7.1,ha='left')
    place(b,116.,12,159.,58.)
    for t,bar in zip(b.texts,b.patches):
        t.set_x(bar.get_x()+bar.get_width()-.6)
        t.set_ha('right')
        t.set_color('white')
        t.set_bbox(None)
    key(b,162.,[patch('Astrocytes',RUST),patch('Other groups',NAVY),
               line('Full effect',GREY,':',.8)],size=7.0)
    place(c,116.,84.,159.,130.)
    for t,point in zip(c.texts,c.collections[1::3]):
        t.set_x(point.get_offsets()[0,0])
        t.set_ha('center')
    key(c,162.,[dot('Full effect',GREY,'o',4.1,True),dot('Astro TM',sup.BLUE),
                dot('Neuron TM',RUST,'s'),dot('ECS',BLUE,'^')],size=7.05)
    return fig


def s3():
    fig=start(src.format_main_figure(sup.s3_matched()))
    a,b,c,d=fig.axes
    tags(fig,a=(3,3),b=(65,3),c=(126,3),d=(3,71))
    for ax,x,r,caption in [(a,15,46,'Astrocytes · TM'),(b,77,108,'Neurons · TM'),(c,128,160,'Hippocampus · ECS')]:
        place(ax,x,18.,r,57.)
        stat=ax.texts[0]
        text(fig,(x+r)/2,8.,caption)
        stat.set_position((.5,1.07))
        stat.set_ha('center')
        stat.set_fontsize(7.)
    b.set_ylabel('Cumulative matched sets (%)',labelpad=2.5)
    key(a,48,[patch('Matched\nsets',sup.REFERENCE),line('Module',RUST,'--')],size=7.05)
    key(b,110,[line('Matched\nsets',sup.BLUE),line('Module',RUST,'--')],size=7.05)
    key(c,162,[patch('Matched\nsets',sup.REFERENCE),dot('Median',sup.BLUE),
               line('Central 95%',sup.BLUE),line('Module',RUST,'--')],size=7.0)
    place(d,46,80.,151.,123.5)
    key(d,154,[patch('No sets reached\nthe module effect','#DCE8EC'),
               patch('At least one set\nreached it','#F3E7D2')],size=7.2,gap=1.12)
    return fig


def cohort_panel(fig, ax):
    """Keep cohort descriptors and disaggregate the male and female sample counts."""
    import re
    labels=[t.get_text() for t in ax.texts]
    assert labels[:4]==['Cohort','Stress exposure','Assay','Control / stress']
    desc=[labels[i:i+4] for i in range(4,len(labels),4)]
    assert len(desc)==4
    rows=[]
    for name,exp,assay,sizes in desc:
        pairs=re.findall(r'(\d+)\s*/\s*(\d+)',sizes)
        assert len(pairs) in [1,2]
        for i,counts in enumerate(pairs):
            suffix=(' (M)',' (F)')[i] if len(pairs)==2 else ''
            rows.append((name+suffix,exp,assay,*map(int,counts)))
    ax.clear()
    ax.set_axis_on()
    place(ax,121.,10,158.,43.)
    ax.set(xlim=(0,9.5),ylim=(4.6,-.6),xticks=[0,2,4,6,8],yticks=[])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Mice per group',fontproperties=REGULAR,color='black')
    for t in ax.get_xticklabels():
        t.set_fontproperties(REGULAR)
        t.set_color('black')
    xt=[8,37,82]
    for x,heading in zip(xt,labels[:3]):
        text(fig,x,7.5,heading,ha='left')
    for i,row in enumerate(rows):
        y=10+(i+.6)*33/5.2
        if i%2==0:
            ax.add_patch(src.Rectangle(((7-121)/37,i-.44),111/37,.88,transform=ax.get_yaxis_transform(),
                                        facecolor=sup.PALE,edgecolor='none',clip_on=False))
        for x,entry in zip(xt,row[:3]):
            text(fig,x,y,entry,ha='left')
        for shift,v,color in zip([-.19,.19],row[3:],[NAVY,RUST]):
            ax.barh(i+shift,v,height=.3,color=color)
            ax.text(v+.22,i+shift,str(v),va='center',fontproperties=REGULAR,fontsize=6.4,color='black')
    key(ax,161,[patch('Control',NAVY),patch('Stress',RUST)])


def s4():
    fig=start(src.format_main_figure(sup.s4_external()))
    a,b,c,d=fig.axes
    tags(fig,a=(3,3),b=(3,54),c=(96,54),d=(3,101))
    cohort_panel(fig,a)
    place(b,26,60,70.,88.5)
    key(b,73.,[dot('By cohort',NAVY),dot('By sex',BLUE),line('95% CI',GREY)],size=7.2)
    place(c,111.,60,158.,88.5)
    key(c,161.,[line('Handling',NAVY,symbol='o'),line('Restraint',RUST,symbol='^')])
    place(d,26,109,151.,133.)
    for t in fig.texts:
        if t.get_text().startswith('GSE84183'):
            t.set_text('GSE84183 · Four slides')
            t.set_position((26/WIDTH,1-101/height(fig)))
    fills={t.get_text():p.get_facecolor() for t,p in zip(d.texts[:8],d.patches)}
    key(d,154.,[patch(k,fills[k]) for k in ('Control','Stress','Stress + FLX','FLX')],size=7.2)
    return fig


def s5():
    fig=start(src.format_main_figure(sup.s5_knockout()))
    a,b,c,d=fig.axes
    tags(fig,a=(3,3),b=(3,41),c=(97,41),d=(97,96))
    place(a,6,8,177.,35.)
    for t in list(fig.texts):
        if t.get_text().startswith('Open diamond'):
            t.remove()
    place(b,19.,48.,68.,127.5)
    # Reserve a separate vertical position for the median within each gene.
    for row,(points,median) in enumerate(zip(b.collections[::2],b.collections[1::2])):
        xy=points.get_offsets().copy()
        xy[:,1]=row+np.linspace(-.30,.12,len(xy))
        points.set_offsets(xy)
        xy=median.get_offsets().copy()
        xy[:,1]=row+.32
        median.set_offsets(xy)
    key(b,71.,[dot('Pdia3',BLUE),dot('Other genes',NAVY),dot('Median',src.INK,'D',5,True),
               line('90th percentile',GREY,'--',.75)],size=7.2,gap=1.05)
    place(c,117.,48.,160.,82.)
    cbar(c,c.images[0],164.,54,78,[0,50,100],'Percentile')
    place(d,117.,101,160.,127.5)
    key(d,163.,[patch('≥19 matches',NAVY),patch('<19 matches',sup.GOLD),
                line('Minimum',GREY,'--',.7)],size=7.05)
    return fig


BUILDERS={'1':one, '2':two, '4':four, '5':five, 'S1':s1, 'S2':s2, 'S3':s3, 'S4':s4, 'S5':s5}


def export(k):
    fig=BUILDERS[k]()
    fig.set_dpi(200)
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    assert not fig.legends
    for ax in fig.axes:
        leg=ax.get_legend()
        if leg:
            bb=leg.get_window_extent(renderer)
            assert leg._ncol==1 and ax.bbox.x1 < bb.x0 and bb.x1 < fig.bbox.x1
    src.save_figure(fig,int(k[-1]),submission_stem=OUT/('Figure_'+k))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('figures',nargs='*')
    args=parser.parse_args()
    src.check_inputs()
    for k in args.figures or BUILDERS:
        export(k)
        print('Exported '+k,flush=True)
