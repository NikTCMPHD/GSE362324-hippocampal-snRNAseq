"""Graphical abstract for the revised hippocampal single-nucleus manuscript."""
from io import BytesIO
from PIL import Image
from make_graphical_abstract import (
    OUT, plt, read, mouse, brain, astrocyte, oligo, excitatory, unresolved,
    culture, stimulator, text, rounded, line, arrow, matched_evidence,
    TEAL, SLATE, DISCOVERY_ACCENT, MOUSE_STRESS,
)


def draw():
    fig = plt.figure(figsize=(183/25.4, 84/25.4), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1100), ylim=(505, 0), aspect='equal')
    ax.set_axis_off()
    text(ax, 36, 35, 'Shared protein-folding transcripts in the stressed mouse hippocampus',
         13, ha='left', weight='bold')
    for x0, x1, label, color in [(36, 276, 'Mouse hippocampus', '#435C71'),
                                  (320, 707, 'Cross-cell-type response', TEAL),
                                  (752, 1063, 'External perturbations', DISCOVERY_ACCENT)]:
        line(ax, [x0,x1], [78,78], color, 1.4)
        text(ax, x0, 101, label, 9.4, ha='left', weight='bold')
    samples = read('15_manuscript/analysis_samples.tsv')
    assert list(samples.groupby('group').size()) == [3, 3]
    mouse(ax, 96, 170, '#B6CCDA')
    mouse(ax, 232, 170, MOUSE_STRESS)
    text(ax, 90, 216, 'Control', 8.4)
    text(ax, 226, 216, 'CUMS', 8.4)
    text(ax, 158, 246, '3 mice per group', 7.7)
    brain(ax, 152, 326, 1.22)
    text(ax, 157, 398, 'Hippocampal snRNA-seq', 8.3)
    text(ax, 157, 425, '{:,} nuclei'.format(int(samples.retained_nuclei.sum())), 7.7)
    for x,icon in zip([362,454,563,660],[astrocyte,oligo,excitatory,unresolved]):
        icon(ax,x,176)
    for a,b,label in [(327,488,'2 glial groups'),(528,694,'2 neuronal groups')]:
        line(ax,[a,a,b,b],[222,228,228,222],'#9EB0BA',.65)
        text(ax,(a+b)/2,253,label,8.1)
    members=read('15_manuscript/gene_sets.tsv')
    assert int(members.shared_15.sum()) == 15
    rounded(ax,325,285,378,104,'#E9F4F0','#C7DCD4',10,.7)
    text(ax,514,321,'Shared 15-gene module',12,weight='bold')
    text(ax,514,357,'Protein-folding genes enriched in all four groups',7.5)
    text(ax,514,418,'CUMS > control at fixed cell-type proportions',7.6)
    arrow(ax,(277,325),(310,325))
    arrow(ax,(708,325),(740,325))
    culture(ax,785,190)
    text(ax,831,155,'Tunicamycin',9.3,ha='left',weight='bold')
    text(ax,831,184,'Cultured astrocytes',8,ha='left')
    text(ax,831,209,'and neurons',8,ha='left')
    line(ax,[752,1063],[247,247],'#D3DDE1',.65)
    stimulator(ax,786,302)
    text(ax,831,281,'ECS vs sham',9.3,ha='left',weight='bold')
    text(ax,831,310,'Hippocampal tissue',8,ha='left')
    text(ax,831,335,'from stressed mice',8,ha='left')
    m=matched_evidence()
    assert len(m)==3
    rounded(ax,750,361,314,71,'#EAF1F7',radius=8)
    text(ax,907,384,'Module score increased in all 3 contrasts',7.6)
    text(ax,907,411,'Above all 10,000 matched sets in each',7.6)
    line(ax,[36,1063],[455,455],'#BCCACF',.7)
    text(ax,550,479,'External hippocampal tissue cohort   |   Chronic stress vs control   −0.140 (Holm P = 0.0833)',7.8)
    return fig


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    stem = OUT / 'graphical_abstract_story'
    fig = draw()
    for ext in ('.pdf','.svg'):
        fig.savefig(str(stem.with_suffix(ext)))
    fig.savefig(str(stem.with_suffix('.png')), dpi=330)
    with BytesIO() as data:
        fig.savefig(data,format='png',dpi=600)
        data.seek(0)
        with Image.open(data) as im:
            im.convert('RGB').save(str(stem.with_suffix('.tiff')),dpi=(600.,600.),compression='tiff_lzw')
    plt.close(fig)

