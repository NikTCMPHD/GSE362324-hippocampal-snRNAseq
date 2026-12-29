"""Draw an original vector summary from the frozen manuscript analysis tables."""

from io import BytesIO
import re

from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, PathPatch
from matplotlib.path import Path
from matplotlib.transforms import Affine2D
from PIL import Image

from make_figures import HERE, DISCOVERY_ACCENT, DISCOVERY_CONTROL, DISCOVERY_CUMS, mpl, plt, read


OUT = HERE / 'figures' / 'graphical_abstract'
WIDTH = 1240
HEIGHT = 496
INK = '#172A3A'
SLATE = '#647687'
TEAL = '#19776F'
PALE_TEAL = '#E9F4F1'
MOUSE_STRESS = '#E1A487'
AMBER = '#9B5B2B'
PURPLE = '#705D85'
REGULAR = 'Arial'
CURVE_CODES = {'M': Path.MOVETO, 'L': Path.LINETO, 'C': Path.CURVE4, 'Z': Path.CLOSEPOLY}

mpl.rcParams.update({
    'font.family': REGULAR,
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
    'text.color': 'black',
})


def text(ax, x, y, label, size=8.5, ha='center', weight='normal'):
    return ax.text(x, y, label, size=size, ha=ha, va='center', weight=weight,
                   color='black', linespacing=1.12)


def rounded(ax, x, y, w, h, fill, edge='none', radius=12, lw=0.75):
    patch = FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size={}'.format(radius),
                           linewidth=lw, edgecolor=edge, facecolor=fill)
    ax.add_patch(patch)


def path(ax, x, y, scale, shape, face, edge, lw=0.95):
    points, codes = [], []
    for command, coordinates in re.findall(r'([MCLZ])([^MCLZ]*)', shape):
        values = [float(value) for value in coordinates.split()]
        if command == 'Z':
            points.append((0, 0))
            codes.append(Path.CLOSEPOLY)
        else:
            points.extend(zip(values[::2], values[1::2]))
            codes.extend([CURVE_CODES[command]] * (len(values) // 2))
    patch = PathPatch(Path(points, codes), facecolor=face, edgecolor=edge, linewidth=lw,
                      capstyle='round', joinstyle='round',
                      transform=Affine2D().scale(scale).translate(x, y) + ax.transData)
    ax.add_patch(patch)


def line(ax, xs, ys, color=SLATE, lw=.9, style='-'):
    ax.plot(xs, ys, color=color, linewidth=lw, linestyle=style, solid_capstyle='round')


def arrow(ax, a, b, color=SLATE, lw=.85, style='-'):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-|>', mutation_scale=7, linewidth=lw,
                                 color=color, linestyle=style, shrinkA=0, shrinkB=0))


def circle(ax, x, y, radius, fill, edge='none', lw=.7):
    ax.add_patch(Circle((x, y), radius, facecolor=fill, edgecolor=edge, linewidth=lw))


def ellipse(ax, x, y, w, h, fill, edge='none', lw=.7, angle=0):
    ax.add_patch(Ellipse((x, y), w, h, angle=angle, facecolor=fill, edgecolor=edge, linewidth=lw))


def mouse(ax, x, y, fill):
    path(ax, x, y, 1, 'M -34 16 C -54 29 -73 28 -68 13 C -66 5 -55 3 -55 -6',
         'none', SLATE, 1.0)
    path(ax, x, y, 1, 'M -43 10 C -50 -1 -43 -19 -22 -23 C -2 -27 10 -18 18 -13 '
         'C 26 -17 33 -14 38 -7 C 43 -4 49 -2 53 3 C 45 8 36 12 27 13 '
         'C 9 26 -29 26 -43 10 Z', fill, INK, .9)
    ellipse(ax, x+24, y-15, 17, 16, '#F5D7CA', INK, .65, -22)
    circle(ax, x+37, y-3, 2.3, INK)
    circle(ax, x+51, y+2, 1.7, INK)
    path(ax, x, y, 1, 'M -21 23 L -30 28 L -14 28 M 15 20 L 22 25 L 33 25', 'none', INK, .8)


def brain(ax, x, y, scale=.9, fill='#E7EDF4', focus=DISCOVERY_CUMS):
    path(ax, x, y, scale,
         'M -57 3 C -61 -14 -51 -29 -32 -34 C -20 -45 2 -45 19 -39 '
         'C 36 -41 53 -24 55 -13 C 63 -8 66 2 61 12 C 57 22 47 22 37 20 '
         'L 32 30 C 28 36 19 33 15 29 C -1 28 -14 25 -26 28 '
         'C -38 29 -51 23 -57 3 Z', fill, INK, .95)
    path(ax, x, y, scale, 'M -42 -12 C -32 -18 -25 -26 -13 -23 '
         'M -20 -34 C -11 -32 -3 -36 5 -31 M 15 -32 C 26 -28 33 -24 40 -16 '
         'M 42 -7 C 49 -3 49 9 39 10 M -48 4 C -43 12 -38 17 -30 15',
         'none', '#9AAAB8', .7)
    path(ax, x, y, scale,
         'M -28 6 C -18 -8 -5 -13 11 -9 C 24 -6 30 3 26 10 '
         'C 23 16 15 17 10 14 C 15 12 20 9 17 6 C 9 -3 -11 -3 -20 9 '
         'C -23 13 -28 11 -28 6 Z', focus, focus, .55)


def astrocyte(ax, x, y):
    circle(ax, x, y, 37, '#ECF3F9')
    path(ax, x, y, 1,
         'M -9 -8 C -13 -18 -25 -20 -29 -33 C -20 -29 -15 -33 -11 -20 '
         'C -5 -22 -6 -32 0 -39 C 4 -32 1 -21 4 -15 C 11 -17 19 -31 27 -32 '
         'C 23 -22 14 -15 15 -8 C 23 -9 29 -19 36 -13 C 28 -10 23 -4 16 0 '
         'C 21 7 30 8 35 17 C 27 16 20 14 13 11 C 8 19 21 26 16 36 '
         'C 10 27 5 23 3 15 C -1 20 -6 28 -14 33 C -15 24 -9 16 -9 11 '
         'C -17 13 -25 24 -35 19 C -27 15 -22 9 -16 3 C -24 -1 -29 -2 -35 -9 '
         'C -24 -10 -20 -5 -14 -6 Z', '#A7CADF', '#386383')
    ellipse(ax, x, y+1, 17, 14, '#E6F4FC', '#386383')


def oligo(ax, x, y):
    circle(ax, x, y, 37, '#E9F4EF')
    for yy in (-19, 15):
        line(ax, [x-35, x+35], [y+yy, y+yy], TEAL, .8)
        for xx in (-18, 23):
            rounded(ax, x+xx-10, y+yy-3.7, 20, 7.4, '#9ACDB9', TEAL, 3.7, .6)
    path(ax, x, y, 1, 'M -6 -4 C -10 -7 -12 -12 -16 -19 M 4 -4 C 6 -11 11 -16 21 -19 '
         'M -5 3 C -10 6 -11 12 -17 15 M 6 2 C 10 7 13 10 22 15',
         'none', TEAL, 1.0)
    ellipse(ax, x, y, 24, 19, '#79B5A0', TEAL)
    circle(ax, x, y, 4.6, '#E8F7F1', TEAL, .55)


def excitatory(ax, x, y):
    circle(ax, x, y, 37, '#F9F0E6')
    path(ax, x, y, 1, 'M 0 -10 C 0 -21 0 -25 -1 -33 M -1 -23 L -14 -34 M 0 -20 L 13 -33 '
         'M -9 10 C -17 14 -25 15 -29 23 M 10 9 C 17 14 21 15 29 19 '
         'M 1 10 C 2 21 -5 26 -5 36 M -5 29 L -15 34', 'none', AMBER, 1.05)
    path(ax, x, y, 1, 'M 0 -18 C 1 -10 11 -1 14 7 C 12 14 -11 15 -14 7 '
         'C -10 0 -2 -10 0 -18 Z', '#E3AF76', AMBER)
    circle(ax, x, y+5, 4.7, '#FAEEDC', AMBER, .55)


def unresolved(ax, x, y):
    circle(ax, x, y, 37, '#F1EDF5')
    path(ax, x, y, 1,
         'M -8 -6 C -17 -12 -19 -23 -27 -27 M -16 -16 L -28 -15 '
         'M 2 -9 C 6 -18 6 -26 16 -32 M 7 -22 L 20 -21 M 8 0 C 17 0 26 -3 32 -9 '
         'M 21 -3 L 31 4 M 9 6 C 18 10 25 17 25 26 '
         'M -2 10 C -3 22 -7 27 -7 36 M -5 24 L -18 30 '
         'M -9 4 C -19 5 -23 11 -32 16', 'none', PURPLE, 1)
    ellipse(ax, x, y, 24, 21, '#AA98BD', PURPLE, .9, -15)
    circle(ax, x+1, y-1, 5, '#F0E9F6', PURPLE, .6)


def culture(ax, x, y):
    ellipse(ax, x, y+3, 61, 28, '#C3DEE8', '#477890', .85)
    ellipse(ax, x, y-4, 61, 25, '#E8F5F7', '#477890', .85)
    for ox, oy, tilt in [(-13,-4,-10), (4,-8,22), (16,-2,-18), (-1,2,15)]:
        ellipse(ax, x+ox, y+oy, 11, 5, '#D9B8C9', '#885F7A', .45, tilt)
        circle(ax, x+ox, y+oy, 1.15, '#885F7A')
    path(ax, x, y, 1, 'M 2 -29 L 21 -48 L 30 -39 L 9 -21 L 1 -20 L 2 -29 Z',
         '#F1F6FA', INK, .75)
    path(ax, x, y, 1, 'M 26 -43 L 32 -50 L 36 -46 L 30 -39 Z', '#9ABFD0', INK, .65)
    path(ax, x, y, 1, 'M 1 -18 C -5 -12 6 -10 3 -17 Z', '#7CAABD', TEAL, .45)


def stimulator(ax, x, y):
    rounded(ax, x-28, y-19, 56, 38, '#D8E9F2', '#466D83', 6, .9)
    rounded(ax, x-22, y-13, 43, 21, '#F3FAFD', '#688B9E', 3, .7)
    path(ax, x, y, 1, 'M -16 -3 L -10 -3 L -10 -9 L -2 -9 L -2 2 L 8 2 L 8 -6 L 14 -6',
         'none', DISCOVERY_ACCENT, 1)
    circle(ax, x-16, y+13, 1.6, TEAL)
    circle(ax, x-10, y+13, 1.6, DISCOVERY_CONTROL)
    path(ax, x, y, 1, 'M -8 19 L -8 27 C -8 30 -17 29 -17 35 M 8 19 L 8 27 '
         'C 8 31 16 29 16 35', 'none', SLATE, .8)


def section(ax, x0, x1, title, color):
    text(ax, (x0+x1)/2, 39, title, 10.4, weight='bold')
    line(ax, [x0, x1], [62, 62], color=color, lw=1.15)


def matched_evidence():
    table = read('16_module_deepening/matched_comparisons.tsv')
    compare = table[(table.analysis == 'primary') & (table.log2_caliper == 1)]
    compare = compare.set_index('context').loc[['astro_WT', 'neuron_WT', 'ect_in_stress']]
    assert (compare.draws == 10000).all() and (compare.observed > compare.reference_max).all()
    return compare


def draw():
    fig = plt.figure(figsize=(183/25.4, 73.2/25.4), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, WIDTH), ylim=(HEIGHT, 0), aspect='equal')
    ax.set_axis_off()

    samples = read('15_manuscript/analysis_samples.tsv')
    cohort = samples.groupby('group').size()
    nuclei = int(samples.retained_nuclei.sum())
    assert (cohort.loc[['Control', 'CUMS']] == 3).all() and nuclei == 50127
    nes = read('07_protein_folding_scope/data/protein_folding_gsea.tsv')
    assert len(nes) == 4 and (nes.nes > 0).all()
    members = read('15_manuscript/gene_sets.tsv')
    assert int(members.shared_15.sum()) == 15
    match = matched_evidence()
    tissue = read('14_in_vivo_interventions/data/module_effects.tsv')
    stress = tissue.loc[(tissue.study == 'GSE123027') & (tissue['set'] == 'shared_15')
                        & (tissue.comparison == 'stress_vs_control')].iloc[0]

    section(ax, 29, 300, 'Mouse hippocampus', DISCOVERY_CONTROL)
    section(ax, 337, 806, 'Shared transcriptional response', TEAL)
    section(ax, 861, 1211, 'Public perturbation datasets', DISCOVERY_ACCENT)

    mouse(ax, 91, 121, '#BBCDDD')
    mouse(ax, 221, 121, MOUSE_STRESS)
    text(ax, 87, 172, 'Control (n = 3)', 8.1)
    text(ax, 224, 172, 'CUMS (n = 3)', 8.1)
    line(ax, [87, 87, 224, 224], [193, 205, 205, 193])
    arrow(ax, (155, 205), (155, 226))
    brain(ax, 155, 274, 1.05)
    text(ax, 155, 334, 'Single-nucleus RNA-seq', 9.2, weight='bold')
    text(ax, 155, 359, '{:,} nuclei from 6 mice'.format(nuclei), 8.35)
    text(ax, 155, 383, 'Animal-level pseudobulk', 7.6)
    arrow(ax, (280, 244), (326, 244))

    cell_positions = [386, 510, 634, 758]
    for x, icon, name in zip(cell_positions, [astrocyte, oligo, excitatory, unresolved],
                             ['Astrocytes', 'Mature\noligodendrocytes',
                              'Excitatory\nneurons', 'Neurons, subtype\nunresolved']):
        icon(ax, x, 123)
        text(ax, x, 180, name, 7.25)
        line(ax, [x, x], [207, 218], '#7D9A94', .7)
    line(ax, [cell_positions[0], cell_positions[-1]], [218, 218], '#7D9A94', .7)
    text(ax, 571, 246, 'Positive enrichment of protein folding genes', 8.8)
    text(ax, 571, 268, 'NES {:.2f}–{:.2f}'.format(nes.nes.min(), nes.nes.max()), 7.7)

    rounded(ax, 350, 292, 453, 103, PALE_TEAL, '#BED8D0', 14, .8)
    for row in range(3):
        for col in range(5):
            circle(ax, 383+col*14.5, 323+row*15, 4.8,
                   ['#19776F', '#57A396', '#81B9AE'][(row+col) % 3])
    text(ax, 466, 329, 'Shared 15-gene module', 11.7, ha='left', weight='bold')
    text(ax, 466, 358, 'Membership fixed for external analyses', 7.6, ha='left')

    dashed = (0, (3, 2.5))
    line(ax, [803, 832], [343, 343], SLATE, .85, dashed)
    line(ax, [832, 832], [144, 343], SLATE, .85, dashed)
    arrow(ax, (832, 144), (853, 144), SLATE, .85, dashed)
    arrow(ax, (832, 286), (853, 286), SLATE, .85, dashed)

    rounded(ax, 861, 82, 350, 127, '#EFF6F9', '#D0E1E9')
    culture(ax, 906, 150)
    text(ax, 952, 105, 'Tunicamycin', 9.9, ha='left', weight='bold')
    text(ax, 952, 130, 'WT astrocytes and neurons', 7.65, ha='left')
    text(ax, 952, 157, 'Higher module scores', 8.35, ha='left', weight='bold')
    text(ax, 952, 181, 'GSE200742', 7.3, ha='left')

    rounded(ax, 861, 221, 350, 152, '#EFF6F9', '#D0E1E9')
    stimulator(ax, 906, 282)
    text(ax, 952, 253, 'Electroconvulsive\nstimulation (ECS)', 9.5, ha='left', weight='bold')
    text(ax, 952, 288, 'Hippocampus of CUS mice', 7.65, ha='left')
    text(ax, 952, 315, 'Higher score vs. sham', 8.35, ha='left', weight='bold')
    text(ax, 952, 342, 'GSE123027', 7.3, ha='left')
    text(ax, 1036, 395, 'CUS vs. control  {:0.3f} (adj. P = {:0.4f})'.format(stress.effect, stress.holm_p)
         .replace('-', '−'), 7.4)

    rounded(ax, 29, 426, 1182, 49, '#EAF2F6', radius=10)
    text(ax, 620, 450,
         'In each perturbation contrast, 0/{:,} same-pathway matched sets reached the observed effect'.format(
             int(match.draws.iloc[0])), 8.75, weight='bold')

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for label in ax.texts:
        box = label.get_window_extent(renderer)
        assert box.x0 > 0 and box.y0 > 0 and box.x1 < fig.bbox.width and box.y1 < fig.bbox.height
    return fig


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / 'graphical_abstract_en'
    fig = draw()
    fig.savefig(str(stem.with_suffix('.svg')))
    fig.savefig(str(stem.with_suffix('.pdf')))
    fig.savefig(str(stem.with_suffix('.png')), dpi=330)
    with BytesIO() as buffer:
        fig.savefig(buffer, format='png', dpi=600)
        buffer.seek(0)
        with Image.open(buffer) as canvas:
            canvas.convert('RGB').save(str(stem.with_suffix('.tiff')),
                                       dpi=(600.0, 600.0), compression='tiff_lzw')
    plt.close(fig)


if __name__ == '__main__':
    main()
