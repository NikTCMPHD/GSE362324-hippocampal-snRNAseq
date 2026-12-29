"""Render the manuscript figures from the checked, frozen analysis tables."""

import argparse
import gzip
import hashlib
from io import BytesIO
from pathlib import Path

import matplotlib as mpl

mpl.use('Agg')

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.ft2font import FT2Font
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, Rectangle
from PIL import Image


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
OUTPUT = HERE / 'figures'
SUBMISSION_OUTPUT = OUTPUT / 'submission'
WIDTH_MM = 183
AXIS_WIDTH = .75
CTRL = '#556D7D'
STRESS = '#AA4E27'
STIM = '#16786F'
INK = '#202D37'
MUTED = '#5B6570'
GROUPS = ['astrocytes', 'mature_oligodendrocytes', 'excitatory_neurons', 'neurons_subtype_unresolved']
GROUP_LABELS = ['Astrocytes', 'Mature oligodendrocytes', 'Excitatory neurons', 'Neurons, subtype unresolved']
SET_LABELS = {'fixed_155': '155-gene set', 'shared_15': 'Shared 15 genes'}
DIVERGING = LinearSegmentedColormap.from_list('fold_change', ['#31577A', '#F4F5F5', '#A44B29'])
DISCOVERY_CONTROL = '#344C65'
DISCOVERY_CUMS = '#A34008'
DISCOVERY_ACCENT = '#0072A8'
DISCOVERY_RAMP = LinearSegmentedColormap.from_list('discovery_increase', ['#FAF6F0', '#E6B98D', '#9C3C08'])
BLUE_TINT = '#EDF3F8'
RUST_TINT = '#FBF1E9'
NEUTRAL_TINT = '#F4F6F8'
SHORT_CELL_NAMES = ['Astrocytes', 'Mature OLs', 'Exc. neurons', 'Unresolved neurons']
COMPACT_CELL_NAMES = ['Astro', 'Mature OL', 'Exc.', 'Unres.']

mpl.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': 6.5,
    'text.color': INK, 'axes.labelcolor': INK, 'axes.edgecolor': INK, 'axes.linewidth': .55,
    'axes.spines.right': False, 'axes.spines.top': False, 'axes.titlesize': 6.5, 'axes.titlepad': 4,
    'axes.labelpad': 2.5, 'xtick.major.pad': 2.1, 'ytick.major.pad': 2.1,
    'xtick.labelsize': 6.1, 'ytick.labelsize': 6.1, 'xtick.color': INK, 'ytick.color': INK,
    'xtick.major.size': 2.3, 'ytick.major.size': 2.3, 'legend.frameon': False, 'legend.fontsize': 6.15,
    'xtick.major.width': .55, 'ytick.major.width': .55,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic',
    'mathtext.bf': 'Arial:bold', 'mathtext.cal': 'Arial', 'mathtext.default': 'regular',
    'svg.fonttype': 'none', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'figure.facecolor': 'white',
})


def read(path):
    opener = gzip.open if path.endswith('.gz') else open
    with opener(PROJECT / path, 'rt', encoding='utf-8', newline='') as source:
        return pd.read_csv(source, sep='\t')


def check_inputs():
    sources = read('15_manuscript/source_sha256.tsv')
    for row in sources.itertuples(index=False):
        path = PROJECT / row.source_relative_to_project
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b''):
                digest.update(chunk)
        if path.stat().st_size != row.bytes or digest.hexdigest() != row.sha256:
            raise ValueError('A locked source changed: {}'.format(row.source_relative_to_project))


def new_figure(height_mm):
    return plt.figure(figsize=(WIDTH_MM / 25.4, height_mm / 25.4))


def panel(fig, letter, title, x, y):
    fig.text(x, y, letter, fontsize=9, fontweight='bold', va='baseline')
    fig.text(x + .025, y, title, fontsize=8.1, fontweight='bold', va='baseline')


def categorical_y_axis(ax):
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)


def mean_points(ax, values, x, color, markers=None, width=.15):
    values = np.asarray(values, dtype=float)
    offsets = np.linspace(-width, width, len(values)) if len(values) > 1 else [0]
    if markers is None:
        markers = ['o'] * len(values)
    for value, dx, marker in zip(values, offsets, markers):
        ax.scatter(x + dx, value, s=15, c=color, marker=marker, edgecolors='white', linewidths=.35, zorder=4)
    ax.hlines(values.mean(), x - width - .035, x + width + .035, color=color, linewidth=1.2, zorder=3)


def y_labels(ax, labels):
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    ax.set_ylim(len(labels) - .5, -.5)


def forest(ax, effect, low, high, labels, colors, limits, xlabel, right_labels=None):
    categorical_y_axis(ax)
    ax.axvline(0, color=MUTED, linewidth=.65, linestyle=(0, (3, 3)))
    y_labels(ax, labels)
    ax.set_xlim(*limits)
    ax.set_xlabel(xlabel)
    for i, (point, left, right, color) in enumerate(zip(effect, low, high, colors)):
        ax.hlines(i, left, right, color=color, linewidth=1.0, zorder=3)
        ax.scatter(point, i, c=color, s=17, zorder=4, edgecolors='white', linewidths=.4)
        if right_labels:
            ax.text(1.03, i, right_labels[i], transform=ax.get_yaxis_transform(), fontsize=6.3,
                    va='center', ha='left')


def p_text(value):
    if value < .001:
        mantissa, exponent = '{:.2e}'.format(value).split('e')
        return r'${}\times10^{{{}}}$'.format(mantissa, int(exponent))
    return '{:.3g}'.format(value)



def key(fig, items, x, y):
    handles = [Line2D([0], [0], linestyle='none', marker=marker, markersize=4.1,
                      markerfacecolor=color, markeredgecolor=color, label=label)
               for label, color, marker in items]
    fig.legend(handles=handles, loc='center left', bbox_to_anchor=(x, y), ncol=len(items),
               borderaxespad=0, handletextpad=.40, columnspacing=1.0)


def box(ax, x, y, w, h, title, sub, fill='white'):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor='#ADB9C3',
                           linewidth=.50, transform=ax.transAxes))
    ax.text(x + w / 2, y + h * .66, title, transform=ax.transAxes, ha='center', va='center',
            fontsize=7, fontweight='bold')
    ax.text(x + w / 2, y + h * .29, sub, transform=ax.transAxes, ha='center', va='center',
            fontsize=6.2, linespacing=1.12)


def arrow(ax, left, right):
    ax.annotate('', xy=right, xytext=left, xycoords=ax.transAxes,
                arrowprops={'arrowstyle': '->', 'color': MUTED, 'lw': .72, 'shrinkA': 1, 'shrinkB': 1})


def contrasting_text(rgba):
    rgb = np.asarray(rgba[:3])
    linear = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055) ** 2.4)
    luminance = np.dot(linear, [.2126, .7152, .0722])
    return 'white' if luminance < .179 else 'black'


def heatmap(fig, ax, colorbar_coords, matrix, columns, genes, cmap, bounds,
            show_values=False, scale_label=r'$\log_2$ FC', compact_genes=False):
    lo, hi = bounds
    img = ax.pcolormesh(np.arange(matrix.shape[1]+1), np.arange(matrix.shape[0]+1), matrix,
                        cmap=cmap, norm=Normalize(lo, hi), edgecolors='white', linewidth=.35)
    ax.set_yticks(np.arange(len(genes)) + .5)
    ax.set_yticklabels(genes)
    if compact_genes:
        for label in ax.get_yticklabels():
            label.set_gid('compact-text')
    ax.set_xticks(np.arange(len(columns)) + .5)
    ax.set_xticklabels(columns, linespacing=1.02)
    ax.xaxis.tick_top()
    ax.tick_params(axis='both', length=0, pad=3)
    ax.set_xlim(0, len(columns))
    ax.set_ylim(len(genes), 0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cax = fig.add_axes(colorbar_coords)
    ticks = [lo, 0, hi] if lo < 0 else [lo, hi / 2, hi]
    cbar = fig.colorbar(img, cax=cax, ticks=ticks)
    cbar.solids.set_rasterized(False)
    cbar.outline.set_linewidth(AXIS_WIDTH)
    cbar.ax.set_title(scale_label, loc='left', fontsize=6.1)
    cbar.ax.tick_params(length=2, labelsize=6)
    if show_values:
        for i, j in np.ndindex(matrix.shape):
            value = matrix[i, j]
            ax.text(j + .5, i + .5, '{:.2f}'.format(value), ha='center', va='center', gid='compact-text')


def core_genes():
    membership = read('15_manuscript/gene_sets.tsv')
    selected = membership.loc[membership.shared_15, 'gene_symbol'].sort_values().tolist()
    assert len(membership) == 155 and len(selected) == len(set(selected)) == 15
    return membership, selected


def matched_reference_effects(context, gene_effects):
    folder = '16_module_deepening/'
    metrics = read(folder + 'matched_comparisons.tsv')
    primary = metrics[(metrics['analysis'] == 'primary') & (metrics.log2_caliper == 1)]
    summary = primary.set_index('context').loc[context]
    draws = read(folder + context + '_matched_sets_1.tsv.gz')
    lookup = gene_effects.set_index('feature_id')[context]
    effects = lookup.reindex(draws.values.ravel()).values.reshape(draws.shape).mean(axis=1)
    assert draws.shape == (summary.draws, summary.genes) == (10000, 15)
    assert np.isfinite(effects).all()
    assert np.isclose(np.median(effects), summary.reference_median)
    assert np.isclose(effects.max(), summary.reference_max)
    assert summary.observed > effects.max()
    return effects, summary


def discovery_panel(fig, letter, x, y):
    fig.text(x, y, letter, fontsize=12, fontweight=900, color='black',
             va='top', gid='panel-' + letter)


def publication_fonts():
    arial = findfont(FontProperties(family='Arial', weight='normal'), fallback_to_default=False)
    arial_black = findfont(FontProperties(family='Arial', weight='black'), fallback_to_default=False)
    if (FT2Font(arial).postscript_name, FT2Font(arial_black).postscript_name) != ('ArialMT', 'Arial-Black'):
        raise RuntimeError('The main figures require Arial Regular and Arial Black.')
    return FontProperties(fname=arial, size=7.5), FontProperties(fname=arial_black, size=12, weight=900)


def format_main_figure(fig):
    regular, panel_type = publication_fonts()
    for ax in fig.axes:
        for spine in ax.spines.values():
            spine.set_linewidth(AXIS_WIDTH)
        ax.tick_params(width=AXIS_WIDTH)
    for label in fig.findobj(match=mpl.text.Text):
        tag = label.get_gid() or ''
        label.set_fontproperties(panel_type if tag.startswith('panel-') else regular)
        label.set_color('black')
        if tag == 'compact-text':
            label.set_fontsize(6.5)
            label.set_gid(None)
    return fig


def workflow_icons(rows):
    """Load the original illustration sheet as six independent icon slots."""
    with Image.open(HERE / 'figure_assets' / 'figures_4_5_workflow_icons.png') as sheet:
        w, h = sheet.size
        return [
            sheet.crop((w * col // 3, h * row // 2, w * (col + 1) // 3, h * (row + 1) // 2))
            for row, col in rows
        ]


def place_workflow_icon(fig, asset, x, y, max_width, max_height):
    alpha = asset.getchannel('A')
    x0, y0, x1, y1 = alpha.point(lambda value: 255 if value > 168 else 0).getbbox()
    icon = asset.crop((max(0, x0 - 3), max(0, y0 - 3),
                       min(asset.width, x1 + 3), min(asset.height, y1 + 3)))
    scale = min(max_width / icon.width, max_height / icon.height)
    width = icon.width * scale / WIDTH_MM
    height = icon.height * scale / (fig.get_figheight() * 25.4)
    ax = fig.add_axes([x - width / 2, y - height / 2, width, height])
    ax.imshow(np.asarray(icon), interpolation='none')
    ax.set_axis_off()


def glial_go_panel(fig):
    directory = '04_external_validation/data/'
    terms = ['GO:0006457', 'GO:0050801', 'GO:0097190', 'GO:0071384']
    labels = ['Protein folding', 'Ion homeostasis', 'Apoptotic signaling', 'Corticosteroid\nresponse']
    ax = fig.add_axes([.146, .785, .223, .170])
    categorical_y_axis(ax)
    y_labels(ax, labels)
    ax.set_xlim(1.30, 2.24)
    ax.set_xticks([1.4, 1.8, 2.2])
    ax.set_xlabel('Normalized enrichment score', labelpad=2)
    ax.get_yticklabels()[0].set_fontweight('bold')
    for file, offset, marker in [('gsea_full.tsv.gz', -.13, 'o'),
                                 ('mature_oligodendrocyte_go_full.tsv.gz', .13, 'D')]:
        annotated = read(directory + file)
        selected = annotated[annotated.fit_id == 'main'].set_index('pathway').loc[terms]
        for i, (nes, fdr) in enumerate(zip(selected.NES, selected.padj)):
            ax.scatter(nes, i + offset, s=18, marker=marker, edgecolors=DISCOVERY_CONTROL,
                       facecolors=DISCOVERY_CONTROL if fdr < .05 else 'white', linewidths=.72, zorder=3)
    handles = [Line2D([0], [0], marker=marker, linestyle='none', markersize=3.6,
                      markerfacecolor=fill, markeredgecolor=DISCOVERY_CONTROL, label=label)
               for marker, fill, label in [('o', DISCOVERY_CONTROL, 'Astrocytes'),
                                           ('D', DISCOVERY_CONTROL, 'Mature OLs'),
                                           ('o', 'white', 'Open: FDR ≥ 0.05')]]
    fig.legend(handles=handles, loc='center left', bbox_to_anchor=(.044, .707), ncol=3,
               fontsize=5.7, frameon=False, handletextpad=.32, columnspacing=.65, borderaxespad=0)


def individual_mouse_scores(ax, data, value, show_batch=False):
    for i, group in enumerate(GROUPS):
        for condition, shift, color in [('Control', -.19, DISCOVERY_CONTROL), ('CUMS', .19, DISCOVERY_CUMS)]:
            pick = data[(data.lineage == group) & (data.condition == condition)].sort_values('sample_id')
            assert len(pick) == 3
            markers = (['o' if batch == 1 else 's' for batch in pick.batch] if show_batch
                       else ['o' if condition == 'Control' else '^'] * len(pick))
            mean_points(ax, pick[value], i + shift, color, markers=markers, width=.078)
    ax.set_xlim(-.50, 3.50)
    ax.set_xticks(range(len(GROUPS)))
    ax.set_xticklabels(COMPACT_CELL_NAMES)


def figure_2():
    fig = new_figure(163)
    study = '07_protein_folding_scope/data/'
    enrich = read(study + 'protein_folding_gsea.tsv').set_index('lineage').loc[GROUPS]
    module_effects = read(study + 'lineage_effects.tsv')
    effects = module_effects.loc[module_effects['mode'] == 'fixed_155_common_z'].set_index('lineage').loc[GROUPS]
    shared = module_effects.loc[module_effects['mode'] == 'shared_detectable_common_z'].set_index('lineage').loc[GROUPS]
    camera = read(study + 'protein_folding_camera.tsv').set_index('lineage').loc[GROUPS]
    scores = read(study + 'lineage_scores.tsv')
    scores = scores.loc[scores['mode'] == 'fixed_155_common_z']
    assert (effects.loo_same_direction == 6).all() and (enrich.nes > 0).all()
    assert (shared.detected_genes == 149).all() and (camera.Direction == 'Up').all()

    discovery_panel(fig, 'a', .017, .980)
    glial_go_panel(fig)
    discovery_panel(fig, 'b', .422, .980)
    ranks = read('15_manuscript/figure_2_rank_source.tsv.gz')
    frozen_genes = read(study + 'protein_folding_gene_effects.tsv')
    fixed_ids = set(frozen_genes.feature_id)
    for i, (lineage, label, row) in enumerate(zip(GROUPS, SHORT_CELL_NAMES, enrich.itertuples())):
        pick = ranks.loc[ranks.lineage == lineage].sort_values(['signed_ql', 'feature_id'], ascending=[False, True])
        hit = pick.hit.values
        weights = np.abs(pick.signed_ql.values)
        steps = np.where(hit, weights / weights[hit].sum(), -1 / (len(hit) - hit.sum()))
        walk = np.r_[0, steps.cumsum()]
        peak = walk.argmax()
        leading = set(pick.iloc[:peak].loc[pick.hit.iloc[:peak], 'feature_id'])
        baseline = set(frozen_genes.loc[(frozen_genes.lineage == lineage) & frozen_genes.leading_edge, 'feature_id'])
        assert hit.sum() == row.tested_genes and len(leading) == row.leading_edge_genes
        assert leading & fixed_ids == baseline and np.isclose(walk[-1], 0)

        x0 = [.482, .762][i % 2]
        y0 = [.819, .620][i // 2]
        ax = fig.add_axes([x0, y0, .219, .143])
        percent = np.linspace(0, 100, len(walk))
        ax.axhline(0, lw=.45, color='#79828A')
        ax.plot(percent, walk, color=DISCOVERY_CUMS, lw=1.03)
        ax.vlines(percent[1:][hit], -.090, -.035, color=DISCOVERY_CONTROL, lw=.23, alpha=.64)
        ax.scatter(percent[peak], walk[peak], color=DISCOVERY_CUMS, s=8, zorder=3)
        ax.set(xlim=(0, 100), ylim=(-.115, .62), xticks=[0, 50, 100], yticks=[0, .25, .5])
        ax.tick_params(labelsize=5.4)
        ax.text(.98, .98, 'NES {:.2f}\nFDR {}'.format(row.nes, p_text(row.fdr)),
                transform=ax.transAxes, ha='right', va='top', fontsize=5.5, linespacing=1.18,
                bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': 0.6})
        if i % 2 == 0:
            ax.set_ylabel('Running ES', fontsize=5.9)
        ax.set_xlabel(label, fontsize=6)
    fig.text(.732, .540, 'Gene rank (%)', fontsize=5.9, ha='center')

    discovery_panel(fig, 'c', .017, .654)
    table = fig.add_axes([.047, .538, .323, .102])
    table.set_axis_off()
    table.set_ylim(0, 1)
    table.axhline(.76, color='#B7C2CA', lw=.5)
    table.axhline(.02, color='#B7C2CA', lw=.5)
    table.text(.01, .94, 'Cell group', fontsize=6.1, fontweight='bold', va='top')
    table.text(.61, .94, 'Direction', fontsize=6.1, fontweight='bold', ha='center', va='top')
    table.text(.87, .94, 'Holm P', fontsize=6.1, fontweight='bold', ha='center', va='top')
    for i, row in enumerate(camera.itertuples()):
        y = .655 - .178 * i
        if i % 2 == 0:
            table.axhspan(y - .089, y + .089, color=NEUTRAL_TINT, zorder=0)
        table.text(.01, y, SHORT_CELL_NAMES[i], fontsize=6.05, va='center')
        table.text(.61, y, 'Up', fontsize=6.05, ha='center', va='center')
        table.text(.87, y, p_text(row.holm_p_four_lineages), fontsize=6.05, ha='center', va='center')

    discovery_panel(fig, 'd', .017, .479)
    ax = fig.add_axes([.104, .296, .365, .154])
    individual_mouse_scores(ax, scores, 'score', show_batch=True)
    ax.set_ylabel('Standardized score')
    key(fig, [('Control', DISCOVERY_CONTROL, 'o'), ('CUMS', DISCOVERY_CUMS, 'o'),
              ('Batch 1', MUTED, 'o'), ('Batch 2', MUTED, 's')], .073, .231)

    discovery_panel(fig, 'e', .516, .479)
    ax = fig.add_axes([.678, .296, .229, .154])
    effect_label = 'CUMS − control (standardized score)'
    forest(ax, effects.beta, effects.ci_low, effects.ci_high, SHORT_CELL_NAMES, [DISCOVERY_CUMS]*4, (-.04, .48),
           effect_label, [p_text(p) for p in effects.holm_p_within_mode])
    ax.set_xticks([0, .1, .2, .3, .4])
    ax.text(1.03, 1.04, 'Holm P', transform=ax.transAxes, fontsize=6.2, color=MUTED)

    discovery_panel(fig, 'f', .017, .206)
    ax = fig.add_axes([.166, .079, .229, .103])
    forest(ax, effects.beta, effects.loo_min, effects.loo_max, SHORT_CELL_NAMES, [DISCOVERY_CUMS]*4,
           (-.04, .48), 'Range of refitted effects', ['6/6']*4)
    ax.set_xticks([0, .1, .2, .3, .4])
    ax.text(1.03, 1.02, 'Positive', transform=ax.transAxes, fontsize=6, color=MUTED)
    for i, row in enumerate(effects.itertuples()):
        ax.vlines([row.loo_min, row.loo_max], i-.11, i+.11, color=DISCOVERY_CUMS, linewidth=.54)

    discovery_panel(fig, 'g', .516, .206)
    ax = fig.add_axes([.678, .079, .229, .103])
    categorical_y_axis(ax)
    y_labels(ax, SHORT_CELL_NAMES)
    ax.axvline(0, color=MUTED, lw=.62, linestyle=(0, (3, 3)))
    ax.set_xlim(-.04, .48)
    ax.set_xticks([0, .1, .2, .3, .4])
    ax.set_xlabel('Effect (standardized score)', labelpad=2)
    for table, offset, marker, color in [(effects, -.17, 'o', DISCOVERY_CUMS),
                                         (shared, .17, 'D', DISCOVERY_ACCENT)]:
        for i, row in enumerate(table.itertuples()):
            ax.hlines(i + offset, row.ci_low, row.ci_high, color=color, linewidth=.72)
            ax.scatter(row.beta, i + offset, c=color, marker=marker, s=12, zorder=3)
    key(fig, [('155 genes', DISCOVERY_CUMS, 'o'), ('149 commonly detected genes', DISCOVERY_ACCENT, 'D')], .583, .019)
    return format_main_figure(fig)


def figure_3():
    fig = new_figure(187)
    membership, genes = core_genes()
    leading = int((membership.groups_in_leading_edge == 4).sum())
    stable = int((membership.groups_stably_positive == 4).sum())
    assert (leading, stable) == (19, 16)

    leading_flag = membership.groups_in_leading_edge == 4
    stable_flag = membership.groups_stably_positive == 4
    counts = np.array([(leading_flag & ~stable_flag).sum(), (leading_flag & stable_flag).sum(),
                       (~leading_flag & stable_flag).sum()])
    assert counts.tolist() == [4, 15, 1]
    discovery_panel(fig, 'a', .017, .980)
    ax = fig.add_axes([.245, .824, .640, .148])
    ax.set_axis_off()
    ax.add_patch(Ellipse((.38, .53), .43, .77, transform=ax.transAxes,
                         facecolor='#AFC9DD', edgecolor='#68829D', linewidth=.7, alpha=.63))
    ax.add_patch(Ellipse((.59, .53), .43, .77, transform=ax.transAxes,
                         facecolor='#E6BB93', edgecolor='#A87754', linewidth=.7, alpha=.60))
    for x, count in zip([.261, .485, .71], counts):
        ax.text(x, .54, str(count), transform=ax.transAxes, ha='center', va='center')
    ax.text(.292, .99, 'Shared leading edge ({})'.format(leading), transform=ax.transAxes,
            ha='center', va='top')
    ax.text(.676, .99, 'Positive in every refit ({})'.format(stable), transform=ax.transAxes,
            ha='center', va='top')
    fig.text(.05, .903, '155-gene protein-\nfolding set', ha='left', va='center', linespacing=1.18)
    ax.text(.485, .03, 'Shared module', transform=ax.transAxes, ha='center', va='bottom')

    discovery_panel(fig, 'b', .017, .812)
    stats = read('07_protein_folding_scope/data/protein_folding_gene_effects.tsv')
    matrix = stats.pivot(index='gene_symbol', columns='lineage', values='beta').loc[genes, GROUPS].values
    assert matrix.shape == (15, 4) and (matrix > 0).all()
    ax = fig.add_axes([.096, .509, .454, .269])
    vmax = np.ceil(np.max(matrix) * 2) / 2
    light_ramp = LinearSegmentedColormap.from_list('protein_folding_light', ['#FCF9F5', '#E8CAA9', '#B88358'])
    heatmap(fig, ax, [.580, .539, .011, .200], matrix,
            ['Astrocytes', 'Mature OLs', 'Exc. neurons', 'Unresolved'], genes, light_ramp, (0, vmax), show_values=True)

    discovery_panel(fig, 'c', .698, .812)
    annotation = read('07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv').set_index('gene_symbol')
    terms = ['endoplasmic_reticulum', 'cytosol', 'mitochondrion']
    annotated = annotation.loc[genes, terms].values
    assert annotated.shape == (15, 3)
    assert (annotated.sum(axis=0) == [7, 12, 5]).all()
    ax = fig.add_axes([.712, .509, .251, .269])
    for i in range(len(genes)):
        if i % 2 == 0:
            ax.axhspan(i, i + 1, facecolor='#F1F4F8', edgecolor='none', zorder=0)
    for i, j in np.ndindex(annotated.shape):
        if annotated[i, j]:
            ax.scatter(j + .5, i + .5, s=18, marker='s', c=DISCOVERY_ACCENT, linewidths=0, zorder=3)
    ax.set(xlim=(0, 3), ylim=(15, 0), xticks=[.5, 1.5, 2.5], yticks=np.arange(15) + .5)
    ax.set_xticklabels(['ER', 'Cytosol', 'Mito.'])
    ax.set_yticklabels([])
    ax.xaxis.tick_top()
    ax.tick_params(axis='both', length=0, pad=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    expr = read('15_manuscript/shared_gene_animal_expression.tsv')
    shown = expr.loc[expr.gene_symbol.isin(['Hspa5', 'Pdia3', 'Hspd1'])].tmm_log2_cpm
    low, high = np.floor(shown.min()), np.ceil(shown.max())
    discovery_panel(fig, 'd', .017, .482)
    for pos, gene in enumerate(['Hspa5', 'Pdia3', 'Hspd1']):
        ax = fig.add_axes([.083 + pos * .315, .360, .260, .089])
        individual_mouse_scores(ax, expr[expr.gene_symbol == gene].rename(columns={'group': 'condition'}), 'tmm_log2_cpm')
        ax.set(ylim=(low, high), yticks=np.arange(low, high + 1))
        ax.set_ylabel(r'{} ($\log_2$ CPM)'.format(gene))
    dg_annotation_panels(fig)
    key(fig, [('Control', DISCOVERY_CONTROL, 'o'), ('CUMS', DISCOVERY_CUMS, '^')], .328, .298)
    whole_hippocampus_panel(fig)
    return format_main_figure(fig)


def dg_annotation_panels(fig):
    study = '09_atlas_programs/data/'
    annotations = ['allen_dg_glut_0.80', 'original_cluster_1']
    labels = ['Allen DG Glut', 'Original cluster 1']
    libraries = read(study + 'dg_annotation_comparison_libraries.tsv')
    nuclei = read('02_celltype_qc/data/nuclei_reviewed.tsv.gz')
    atlas = read(study + 'allen_atlas_assignments.tsv.gz')
    assert nuclei.barcode.equals(atlas.barcode) and nuclei.sample_id.equals(atlas['sample'])
    in_allen_dg = (atlas.subclass == '037 DG Glut') & (atlas.bootstrap_support >= .80)
    in_cluster_1 = nuclei.cluster_20221202 == 1
    overlap = (in_allen_dg & in_cluster_1).sum()
    size = libraries.groupby('annotation').nuclei.sum().loc[annotations]
    assert tuple(size) == (in_allen_dg.sum(), in_cluster_1.sum())

    scores = read(study + 'dg_annotation_comparison_scores.tsv')
    scores = scores[(scores.coverage == 'shared_coverage') & (scores.set_size == 15)]
    assert scores.groupby('annotation')['sample'].nunique().loc[annotations].eq(6).all()
    discovery_panel(fig, 'e', .017, .272)
    ax = fig.add_axes([.087, .155, .384, .091])
    for i, annotation in enumerate(annotations):
        for condition, shift, color, marker in [('Control', -.17, DISCOVERY_CONTROL, 'o'),
                                                 ('CUMS', .17, DISCOVERY_CUMS, '^')]:
            values = scores.loc[(scores.annotation == annotation) & (scores.condition == condition)]
            assert len(values) == 3
            mean_points(ax, values.sort_values('sample').score, i + shift, color, markers=[marker]*3, width=.078)
    ax.set(xlim=(-.5, 1.5), xticks=[0, 1], ylim=(-1.35, 1.15), yticks=[-1, 0, 1])
    ax.set_xticklabels(['{}\n{:,} nuclei'.format(label, count) for label, count in zip(labels, size)],
                       fontsize=5.9, linespacing=1.10)
    ax.set_ylabel('15-gene score')
    ax.text(.98, 1.028, '{:,} nuclei in both groups'.format(overlap), transform=ax.transAxes,
            ha='right', va='bottom', fontsize=5.9)

    table = read(study + 'dg_annotation_comparison_effects.tsv')
    order = [(name, n) for n in [155, 15] for name in annotations]
    effects = table.loc[table.coverage == 'shared_coverage'].set_index(['annotation', 'set_size']).loc[order]
    assert effects.genes_used.tolist() == [152, 152, 15, 15] and (effects.loo_min > 0).all()
    discovery_panel(fig, 'f', .515, .272)
    ax = fig.add_axes([.663, .155, .167, .091])
    forest(ax, effects.beta, effects.lo, effects.hi,
           ['Allen DG · 155', 'Cluster 1 · 155', 'Allen DG · 15', 'Cluster 1 · 15'],
           [DISCOVERY_CONTROL]*2 + [DISCOVERY_CUMS]*2, (-.085, 1.76),
           'CUMS − control (standardized score)')
    ax.set_xticks([0, .5, 1, 1.5])
    ax.text(1.10, 1.035, 'Holm P', transform=ax.transAxes, fontsize=6.0, fontweight='bold')
    ax.text(1.79, 1.035, 'LOO +', transform=ax.transAxes, fontsize=6.0, fontweight='bold', ha='center')
    for i, row in enumerate(effects.itertuples()):
        ax.text(1.10, i, p_text(row.holm_p_two_gene_sets), transform=ax.get_yaxis_transform(), fontsize=5.9, va='center')
        ax.text(1.79, i, '{}/6'.format(row.loo_same_direction), transform=ax.get_yaxis_transform(),
                fontsize=5.9, va='center', ha='center')


def whole_hippocampus_panel(fig):
    discovery_panel(fig, 'g', .017, .124)
    effects = read('17_composition_sensitivity/data/effects.tsv')
    relevant = effects[(effects.resolution == 'all_retained') & (effects.norm == 'TMM')]
    relevant = relevant.set_index(['scenario', 'set'])
    ax = fig.add_axes([.157, .050, .535, .069])
    categorical_y_axis(ax)
    y_labels(ax, ['Shared 15', '155-gene set'])
    ax.axvline(0, lw=.60, color=MUTED, linestyle=(0, (3, 3)))
    for scenario, shift, color, marker in [
        ('observed', -.18, DISCOVERY_CONTROL, 'o'),
        ('fixed_nuclei', .18, DISCOVERY_ACCENT, 'D'),
    ]:
        x = relevant.loc[[(scenario, 'shared_15'), (scenario, 'fixed_155')]]
        assert len(x) == 2 and (x.loo_same_sign == 6).all()
        y = np.arange(2) + shift
        ax.hlines(y, x.low95, x.high95, color=color, linewidth=.95)
        ax.scatter(x.effect, y, marker=marker, color=color, s=18, linewidths=0, zorder=3)
    ax.set(xlim=(-.016, .48), xticks=[0, .1, .2, .3, .4])
    ax.set_xlabel(r'Whole hippocampus · CUMS − control (mean $\log_2$(CPM + 0.5))')
    handles = [Line2D([0], [0], linestyle='none', marker=m, markersize=4.1, color=c, label=l)
               for l, c, m in [('Observed composition', DISCOVERY_CONTROL, 'o'),
                               ('Fixed composition', DISCOVERY_ACCENT, 'D')]]
    ax.legend(handles=handles, loc='center left', bbox_to_anchor=(1.065, .5),
              handletextpad=.3, borderaxespad=0, labelspacing=.55)


def figure_4():
    fig = new_figure(169)
    study = '11_external_perturbation/data/'
    cells = ['astrocytes', 'neurons']
    effects = read(study + 'module_contrasts.tsv').set_index(['comparison', 'set'])
    scores = read(study + 'module_scores.tsv')
    scores = scores[scores['set'] == 'shared_15']
    assert (scores.groupby(['cell', 'genotype', 'treatment']).size() == 3).all() and len(scores) == 24
    _, genes = core_genes()
    gene_effect = read(study + 'module_gene_effects.tsv')
    wt_comparisons = ['astro_WT', 'neuron_WT']
    matrix = gene_effect.set_index('gene_symbol').loc[genes, wt_comparisons].values
    assert ((matrix > 0).sum(axis=0) == [14, 11]).all()

    discovery_panel(fig, 'a', .017, .980)
    icons = workflow_icons([(0, 0), (0, 1), (0, 2)])
    for icon, x, width, heading, note in zip(
        icons, [.18, .50, .82], [20, 9, 15],
        ['Primary mouse cultures', 'PERK genotype', 'Vehicle or tunicamycin'],
        ['Astrocytes or neurons', 'Wild type or knockout', 'n = 3 biological replicates per combination'],
    ):
        place_workflow_icon(fig, icon, x, .949, width, 11.5)
        fig.text(x, .899, heading, ha='center', va='center')
        fig.text(x, .875, note, ha='center', va='center')
    flow = fig.add_axes([0, .916, 1, .066])
    flow.set_axis_off()
    arrow(flow, (.310, .50), (.372, .50))
    arrow(flow, (.628, .50), (.690, .50))

    for i, (cell, title) in enumerate(zip(cells, ['Astrocytes', 'Neurons'])):
        discovery_panel(fig, 'bc'[i], [.017, .514][i], .848)
        ax = fig.add_axes([.086 + .488 * i, .628, .398, .192])
        for genotype, shift, color, marker in [('WT', -.064, DISCOVERY_ACCENT, 'o'),
                                                  ('KO', .064, DISCOVERY_CUMS, '^')]:
            means = []
            for treatment_x, treatment in enumerate(['C', 'TM']):
                pick = scores[(scores.cell == cell) & (scores.genotype == genotype) & (scores.treatment == treatment)]
                values = pick.sort_values('replicate').tmm_mean_log2cpm.values
                offsets = np.sign(shift) * np.linspace(.044, .112, len(values))
                ax.scatter(treatment_x + shift + offsets, values, s=15,
                           edgecolors=color, marker=marker, facecolors='none', linewidths=.65, zorder=3)
                means.append(values.mean())
            ax.plot(np.arange(2) + shift, means, color=color, lw=1.24, marker=marker, markersize=3.9, zorder=4)
        ax.set(xlim=(-.25, 1.25), ylim=(7.2, 9.72), yticks=[7.5, 8.5, 9.5], xticks=range(2))
        ax.set_xticklabels(['Vehicle', 'Tunicamycin'])
        ax.set_xlabel(title)
        if i == 0:
            ax.set_ylabel(r'15-gene score (mean $\log_2$ CPM)')
    key(fig, [('Wild type', DISCOVERY_ACCENT, 'o'), ('PERK knockout', DISCOVERY_CUMS, '^')], .391, .529)

    discovery_panel(fig, 'd', .017, .493)
    subset = effects.loc[
        [(cell, gene_set) for cell in wt_comparisons for gene_set in SET_LABELS]
    ]
    ax = fig.add_axes([.169, .323, .298, .141])
    forest(ax, subset.effect_log2, subset.low_95, subset.high_95,
           ['Astrocytes · 155', 'Astrocytes · 15', 'Neurons · 155', 'Neurons · 15'],
           [DISCOVERY_CONTROL, DISCOVERY_CUMS]*2, (-.10, 2.07), r'TM − vehicle ($\log_2$ CPM)',
           [p_text(p) for p in subset.holm_p])
    ax.set_xticks([0, 1, 2])
    ax.text(1.03, 1.04, 'Holm P', transform=ax.transAxes, fontsize=6.2, color=MUTED)

    discovery_panel(fig, 'e', .583, .493)
    ax = fig.add_axes([.668, .253, .247, .204])
    vmax = np.ceil(np.abs(matrix).max())
    heatmap(fig, ax, [.935, .283, .013, .134], matrix, ['Astrocytes', 'Neurons'], genes,
            DIVERGING, (-vmax, vmax), compact_genes=True)
    for x, n in [(.25, 14), (.75, 11)]:
        ax.text(x, -.033, '{} of 15 up'.format(n), transform=ax.transAxes, ha='center', va='top', fontsize=6.3)

    discovery_panel(fig, 'f', .017, .225)
    comparison = ['astro_KO_minus_WT', 'neuron_KO_minus_WT']
    ko = effects.loc[[(label, 'shared_15') for label in comparison]]
    ax = fig.add_axes([.141, .086, .274, .108])
    forest(ax, ko.effect_log2, ko.low_95, ko.high_95, ['Astrocytes', 'Neurons'], [DISCOVERY_CUMS]*2,
           (-1.16, .10), r'KO − WT response ($\log_2$ CPM)')
    ax.set_xticks([-1, -.5, 0])
    ax.scatter(ko.effect_upperquartile, np.arange(2) + .18, s=14, marker='D', c=DISCOVERY_ACCENT, zorder=4)
    for offset, field, title in [(1.04, 'holm_p', 'TMM P'), (1.38, 'holm_p_upperquartile', 'UQ P')]:
        ax.text(offset, 1.04, title, transform=ax.transAxes, fontsize=5.9, fontweight='bold')
        for i, value in enumerate(ko[field]):
            ax.text(offset, i, p_text(value), transform=ax.get_yaxis_transform(), fontsize=5.8, va='center')
    key(fig, [('TMM with 95% CI', DISCOVERY_CUMS, 'o'), ('Upper-quartile estimate', DISCOVERY_ACCENT, 'D')], .062, .022)

    discovery_panel(fig, 'g', .583, .225)
    ax = fig.add_axes([.705, .086, .253, .108])
    categorical_y_axis(ax)
    y_labels(ax, ['Astrocytes', 'Neurons'])
    for i, context in enumerate(wt_comparisons):
        distribution, summary = matched_reference_effects(context, gene_effect)
        assert np.isclose(summary.observed, effects.loc[(context, 'shared_15'), 'effect_log2'])
        low, middle, high = np.percentile(distribution, [2.5, 50, 97.5])
        ax.hlines(i, distribution.min(), distribution.max(), color=MUTED, linewidth=.65)
        ax.hlines(i, low, high, color='#A9BBC8', linewidth=3, zorder=2)
        ax.scatter(middle, i, s=10, color=DISCOVERY_CONTROL, zorder=3)
        ax.scatter(summary.observed, i, s=22, marker='D', color=DISCOVERY_ACCENT, zorder=3)
    ax.set(xlim=(-.42, 1.75), xticks=[0, .5, 1, 1.5],
           xlabel=r'TM − vehicle ($\log_2$ CPM)')
    key(fig, [('Matched sets', DISCOVERY_CONTROL, 'o'), ('Shared 15', DISCOVERY_ACCENT, 'D')], .669, .022)
    return format_main_figure(fig)


def figure_5():
    fig = new_figure(172)
    study = '14_in_vivo_interventions/data/'
    states = ['control', 'stress', 'stress_ect']
    state_labels = ['Control', 'CUS + sham', 'CUS + ECS']
    sample_sizes = [4, 5, 6]
    colors = [DISCOVERY_CONTROL, DISCOVERY_CUMS, DISCOVERY_ACCENT]
    effects = read(study + 'module_effects.tsv')
    effects = effects[effects.study == 'GSE123027']
    scores = read(study + 'module_scores.tsv')
    scores = scores[scores.study == 'GSE123027']
    assert scores.groupby(['set', 'group']).size().tolist() == sample_sizes * 2

    discovery_panel(fig, 'a', .017, .980)
    control_mouse, stress_mouse, stimulator = workflow_icons([(1, 0), (1, 1), (1, 2)])
    for asset, x, width in [(control_mouse, .18, 20), (stress_mouse, .50, 20),
                            (stress_mouse, .776, 19), (stimulator, .864, 11)]:
        place_workflow_icon(fig, asset, x, .947, width, 10)
    for x, label, size in zip([.18, .50, .82], state_labels, sample_sizes):
        fig.text(x, .897, label, ha='center', va='center')
        fig.text(x, .873, 'n = {} mice'.format(size), ha='center', va='center')

    contrasts = ['stress_vs_control', 'ect_in_stress']
    for i, (name, label) in enumerate(SET_LABELS.items()):
        discovery_panel(fig, 'bc'[i], [.017, .518][i], .839)
        position = [.103 + .478 * i, .609, .383, .150]
        ax = fig.add_axes(position)
        for j, (state, color) in enumerate(zip(states, colors)):
            pick = scores[(scores['set'] == name) & (scores.group == state)].sort_values('gsm')
            mean_points(ax, pick.score, j, color, markers=['o^D'[j]] * len(pick), width=.24)
        ax.set_xlim(-.49, 2.49)
        ax.set_xticks(range(3))
        ax.set_xticklabels(['Control', 'CUS + sham', 'CUS + ECS'], fontsize=6.15)
        ax.set_ylabel(label + '\n' + r'Mean $\log_2$(count + 1)')
        if name == 'shared_15':
            trans = ax.get_xaxis_transform()
            selected = effects.loc[effects['set'] == name].set_index('comparison')
            for j, (contrast, color) in enumerate(zip(contrasts, colors[1:])):
                x0, x1 = j + .055, j + .945
                ax.plot([x0, x0, x1, x1], [1.013, 1.052, 1.052, 1.013], color=color, lw=.65,
                        transform=trans, clip_on=False)
                row = selected.loc[contrast]
                effect = '{:+.3f}'.format(row.effect).replace('-', '−')
                ax.text(j + .5, 1.075, '{}\nHolm P = {}'.format(effect, p_text(row.holm_p)),
                        ha='center', va='bottom', transform=trans, fontsize=5.8)

    discovery_panel(fig, 'd', .017, .549)
    subset = effects.set_index(['set', 'comparison']).loc[
        [(gene_set, condition) for gene_set in SET_LABELS for condition in contrasts]
    ]
    ax = fig.add_axes([.167, .315, .302, .185])
    forest(ax, subset.effect, subset.low_95, subset.high_95,
           ['155 genes · Stress', '155 genes · ECS', 'Shared 15 · Stress', 'Shared 15 · ECS'],
           [DISCOVERY_CUMS, DISCOVERY_ACCENT]*2, (-.265, .267), r'Effect (mean $\log_2$(count + 1))',
           [p_text(p) for p in subset.holm_p])
    ax.set_xticks([-.2, -.1, 0, .1, .2])
    ax.text(1.03, 1.05, 'Holm P', transform=ax.transAxes, ha='left', fontsize=6.3, color=MUTED)

    discovery_panel(fig, 'e', .570, .549)
    ax = fig.add_axes([.659, .315, .303, .185])
    reference, summary = matched_reference_effects('ect_in_stress', read(study + 'GSE123027_gene_effects.tsv'))
    assert np.isclose(summary.observed, subset.loc[('shared_15', 'ect_in_stress'), 'effect'])
    ax.hist(reference, bins=30, color='#A9BBC8', edgecolor='white', linewidth=.35)
    ax.axvline(summary.observed, color=DISCOVERY_ACCENT, linewidth=1.2, zorder=3)
    ax.text(.99, 1.05, 'Shared 15 ({:+.3f})'.format(summary.observed), transform=ax.transAxes, ha='right')
    ax.set(xlim=(-.064, .176), xticks=[-.05, 0, .05, .10, .15],
           xlabel=r'ECS − sham ($\Delta\log_2$(count + 1))', ylabel='Matched sets (count)')

    acute_ecs_panels(fig)
    return format_main_figure(fig)


def acute_ecs_panels(fig):
    study = '18_acute_ecs/data/'
    regions = ['DG', 'CA1', 'CA3']
    scores = read(study + 'mouse_scores.tsv')
    scores = scores[(scores.normalization == 'TMM') & (scores.coverage_rule == 'all_mapped')
                    & (scores['set'] == 'shared_15')]
    effects = read(study + 'effects.tsv')
    effects = effects[(effects.normalization == 'TMM') & (effects.coverage_rule == 'all_mapped')
                      & (effects['set'] == 'shared_15')].set_index('region').loc[regions]
    colors = [DISCOVERY_CONTROL, DISCOVERY_ACCENT]

    discovery_panel(fig, 'f', .017, .237)
    ax = fig.add_axes([.103, .080, .383, .128])
    for i, region in enumerate(regions):
        selected = scores[scores.region == region]
        for offset, condition, color, marker in zip([-.16, .16], ['Sham', 'ECS'], colors, ['o', 'D']):
            group = selected[selected.condition == condition].sort_values('mouse')
            assert group.mouse.nunique() == len(group) == 2
            mean_points(ax, group.score, i + offset, color, markers=[marker] * len(group), width=.072)
        assert np.isclose(selected[selected.condition == 'ECS'].score.mean()
                          - selected[selected.condition == 'Sham'].score.mean(), effects.loc[region, 'effect'])
    ax.set(xlim=(-.48, 2.48), xticks=range(3), xticklabels=regions,
           ylabel='Shared 15 score')
    key(fig, [('Sham (n = 2)', colors[0], 'o'), ('Acute ECS (n = 2)', colors[1], 'D')], .125, .024)

    discovery_panel(fig, 'g', .570, .237)
    ax = fig.add_axes([.658, .080, .254, .128])
    forest(ax, effects.effect, effects.low95, effects.high95, regions, [colors[1]]*3,
           (-.91, 1.62), r'Acute ECS − sham (score difference)',
           [p_text(p) for p in effects.holm_p_six_primary])
    ax.set_xticks([-.5, 0, .5, 1, 1.5])
    ax.text(1.03, 1.05, 'Holm P', transform=ax.transAxes, ha='left', fontsize=6.3)


def figure_1():
    fig = new_figure(152)
    regular, panel_type = publication_fonts()
    left_column, right_column = .017, .548

    def letter(label, x, y):
        fig.text(x, y, label, fontproperties=panel_type, color='black',
                 va='top', gid='panel-' + label)

    def style_axes(ax):
        for spine in ax.spines.values():
            spine.set_linewidth(AXIS_WIDTH)
        ax.tick_params(width=AXIS_WIDTH)

    def centred_key(items, x, y):
        handles = [Line2D([0], [0], linestyle='none', marker=marker, markersize=4.5,
                          markerfacecolor=color, markeredgecolor=color, label=label)
                   for label, color, marker in items]
        fig.legend(handles=handles, loc='center', bbox_to_anchor=(x, y), ncol=len(items),
                   prop=regular, handlelength=1, handletextpad=.48, borderaxespad=0,
                   columnspacing=1.4, frameon=False)

    samples = read('15_manuscript/analysis_samples.tsv').set_index('analysis_sample_id')
    umap = read('15_manuscript/figure_1_umap_source.tsv.gz')
    libraries = read('07_protein_folding_scope/data/lineage_libraries.tsv')
    groups = [
        ('Astrocytes', 'Astro', [2], '#B4517A'),
        ('Mature oligodendrocytes', 'Mature OL', [5], '#408678'),
        ('Excitatory neurons', 'Exc. neuron', [3, 7, 9, 10, 13, 19], '#4B72A1'),
        ('Neurons', 'Unresolved', [1, 6], '#C4854A'),
        ('Oligodendrocyte precursor cells', 'OPC', [11], '#6F669A'),
        ('Microglia', 'Microglia', [12], '#777F41'),
        ('Inhibitory neuron-enriched', 'Inhib. enriched', [8], '#8F4A40'),
        ('Endothelial-enriched vascular cells', 'Endo. enriched', [15], '#3A8395'),
    ]
    other = '#C7CDD1'
    sample_order = ['C1', 'C2', 'C3', 'M1', 'M2', 'M3']
    assert umap.shape[0] == int(samples.retained_nuclei.sum()) == 50127
    assert samples.groupby('group').size().tolist() == [3, 3]

    letter('a', left_column, .980)
    assets = HERE / 'figure_assets'
    with Image.open(assets / 'figure_1a_cohort_and_analysis.png') as sheet:
        mouse_pair = sheet.crop((0, 0, 744, sheet.height))
        analysis_screen = sheet.crop((1490, 0, sheet.width, sheet.height))
    with Image.open(assets / 'figure_1a_nucleus_and_sequencer.png') as original:
        sequencing = original.copy()

    workflow = [
        (.187, mouse_pair, 27, 10.4, 'Mouse cohorts'),
        (.504, sequencing, 25, 10.0, 'Hippocampal snRNA-seq'),
        (.817, analysis_screen, 17, 10.5, 'Animal-level analysis'),
    ]
    for center, asset, max_width, max_height, caption in workflow:
        visible = asset.getchannel('A').point(lambda value: 255 if value > 24 else 0).getbbox()
        x0, y0, x1, y1 = visible
        icon = asset.crop((max(0, x0 - 5), max(0, y0 - 5),
                           min(asset.width, x1 + 5), min(asset.height, y1 + 5)))
        scale = min(max_width / icon.width, max_height / icon.height)
        width = icon.width * scale / WIDTH_MM
        height = icon.height * scale / 152
        icon_axis = fig.add_axes([center - width / 2, .946 - height / 2, width, height])
        icon_axis.imshow(np.asarray(icon), interpolation='none')
        icon_axis.set_axis_off()
        fig.text(center, .897, caption, ha='center', va='center')

    for x, annotation in [
        (.130, 'Control (n = 3)'),
        (.244, 'CUMS (n = 3)'),
        (.504, '50,127 retained nuclei, 2 batches'),
        (.817, 'Cell-group pseudobulk, batch adjusted'),
    ]:
        fig.text(x, .873, annotation, ha='center', va='center')

    workflow_axis = fig.add_axes([0, .910, 1, .068])
    workflow_axis.set_axis_off()
    arrow(workflow_axis, (.314, .50), (.374, .50))
    arrow(workflow_axis, (.627, .50), (.687, .50))

    letter('b', left_column, .851)
    focused_labels = [row[0] for row in groups[:4]]
    contextual = ~umap.reviewed_cell_type.isin(focused_labels)
    assert umap.loc[~contextual, 'review_status'].isin(['lineage_supported', 'lineage_enriched']).all()
    points = [(contextual, other)] + [(umap.reviewed_cell_type == full, color) for full, _, _, color in groups[:4]]
    limits = [(umap[key].min()-1, umap[key].max()+1) for key in ['umap_1', 'umap_2']]

    # The pooled and condition-specific embeddings share one physical scale.
    umap_bottom, umap_width, umap_height = .580, .197, .227

    def scatter_umap(ax, included):
        for eligible, color in points:
            pick = eligible & included
            ax.scatter(umap.loc[pick, 'umap_1'], umap.loc[pick, 'umap_2'], c=color, s=.56,
                       alpha=.72, linewidths=0)
        ax.set_aspect('equal', adjustable='box')
        ax.set(xlim=limits[0], ylim=limits[1], xticks=[], yticks=[])
        style_axes(ax)

    ax = fig.add_axes([.207, umap_bottom, umap_width, umap_height])
    scatter_umap(ax, umap.barcode.notna())
    ax.set_xlabel('UMAP 1')
    ax.set_ylabel('UMAP 2')
    for i, (label, x, y, align) in enumerate([
        ('Astrocytes', .990, .135, 'left'),
        ('Mature OLs', .963, .932, 'left'),
        ('Excitatory\nneurons', -.091, .838, 'right'),
        ('Unresolved\nneurons', -.091, .247, 'right'),
    ]):
        subset = umap.loc[umap.reviewed_cell_type == focused_labels[i], ['umap_1', 'umap_2']]
        target = subset.median().values
        ax.annotate(label, target, xytext=(x, y), textcoords='axes fraction', ha=align, va='center',
                    linespacing=1.12, arrowprops={'arrowstyle': '-', 'color': '#535E67',
                    'lw': .55, 'shrinkA': 2, 'shrinkB': 2})

    letter('c', right_column, .851)
    for i, condition in enumerate(['Control','CUMS']):
        ax = fig.add_axes([.575 + .207 * i, umap_bottom, umap_width, umap_height])
        scatter_umap(ax, umap.group == condition)
        ax.set_xlabel(condition)
    centred_key([('All other nuclei', other, 'o')], .777, .532)

    letter('d', left_column, .495)
    ax = fig.add_axes([.141, .319, .837, .159])
    marker_axis = ax
    genes = ['Aqp4', 'Aldoc', 'Mbp', 'Plp1', 'Slc17a7', 'Camk2a', 'Rbfox3', 'Snap25',
             'Pdgfra', 'Cspg4', 'P2ry12', 'Cx3cr1', 'Gad1', 'Gad2', 'Cldn5', 'Pecam1']
    markers = read('02_celltype_qc/data/marker_expression.tsv.gz')
    markers = markers[(markers.sample_id == 'all') & markers.gene.isin(genes)]
    color_scale = LinearSegmentedColormap.from_list('marker_expression', ['#E2E9EF', '#5076A2', '#243F62'])
    rows = []
    for y, (_, _, clusters, _) in enumerate(groups):
        for x, gene in enumerate(genes):
            m = markers[(markers.cluster.isin(clusters)) & (markers.gene == gene)]
            assert len(m) == len(clusters)
            rows.append((x, y, np.average(m.pct_detected, weights=m.nuclei),
                         np.average(m.mean_log1p_per_10k, weights=m.nuclei)))
    x, y, detections, expression = np.asarray(rows).T
    detected = detections > 0
    dots = ax.scatter(x[detected], y[detected], s=38 * detections[detected] / 100,
                      c=expression[detected], cmap=color_scale,
                      linewidths=.25, edgecolors='#455565', vmin=0)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, ha='center')
    y_labels(ax, [r[1] for r in groups])
    ax.set_xlim(-.63, len(genes) - .37)
    ax.tick_params(axis='both', length=0, pad=3)
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    cax = fig.add_axes([.307, .253, .190, .010])
    cbar = fig.colorbar(dots, cax=cax, orientation='horizontal', ticks=[0, expression.max()])
    cbar.solids.set_rasterized(False)
    cbar.ax.set_xticklabels(['0', '{:.1f}'.format(expression.max())])
    cbar.ax.tick_params(length=2, width=AXIS_WIDTH, pad=2)
    cbar.outline.set_linewidth(AXIS_WIDTH)
    fig.text(.402, .273, 'Mean log-normalized expression', ha='center', va='bottom')
    sax = fig.add_axes([.645, .251, .136, .027])
    sax.set_axis_off()
    sax.scatter([.25, .75], [.40, .40], s=[9.5, 38], c='#B6C4D1', edgecolors='#455565', linewidths=.32)
    sax.set_xlim(0, 1)
    sax.set_ylim(0, 1)
    for x, label in [(.25, '25%'), (.75, '100%')]:
        sax.text(x, -.10, label, transform=sax.transAxes, ha='center', va='top')
    fig.text(.713, .273, 'Nuclei expressing marker', ha='center', va='bottom')

    letter('e', left_column, .212)
    ax = fig.add_axes([.125, .090, .383, .100])
    counts = libraries.pivot(index='sample_id', columns='lineage', values='nuclei').loc[sample_order, GROUPS]
    total = samples.loc[sample_order, 'retained_nuclei'].values
    rest = total - counts.sum(axis=1).values
    assert (rest >= 0).all()
    percent = np.vstack([counts.values.T, rest]) / total * 100
    assert np.allclose(percent.sum(axis=0), 100)
    cmap = LinearSegmentedColormap.from_list('composition', ['#FAFCFC', '#C8D6E1', '#899FAF'])
    ax.pcolormesh(np.arange(7) - .5, np.arange(6) - .5, percent, cmap=cmap,
                  vmin=0, vmax=np.ceil(percent.max()), edgecolors='white', linewidths=.28)
    ax.set(xlim=(-.5, 5.5), ylim=(4.5, -.5))
    ax.set_xticks(range(len(sample_order)))
    batches = samples.loc[sample_order, 'batch'].values
    ax.set_xticklabels(['{} (B{})\n{:,}'.format(m, b, n) for m, b, n in zip(sample_order, batches, total)],
                       linespacing=1.04)
    ax.set_yticks(range(5))
    ax.set_yticklabels(['Astrocytes', 'Mature OLs', 'Exc. neurons', 'Unresolved', 'Other nuclei'])
    ax.tick_params(length=0, pad=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for i, j in np.ndindex(percent.shape):
        value = percent[i, j]
        ax.text(j, i, '{:.0f}%'.format(value), ha='center', va='center', gid='composition-percentage')
    ax.axvline(2.5, color='white', lw=1.2)
    fig.text(.3165, .020, 'Mouse ID (batch) and total nuclei', ha='center')

    letter('f', right_column, .212)
    qc = read('02_celltype_qc/data/sample_qc.tsv').set_index('sample_id').loc[sample_order]
    assert (qc.nuclei.values == total).all()
    for i, (prefix,title) in enumerate([('genes', 'Genes per nucleus'), ('umi', 'UMIs per nucleus')]):
        ax = fig.add_axes([.632 + .213*i, .072, .144, .118])
        ax.set_yscale('log')
        ax.set_ylabel(title)
        style_axes(ax)
        for j, (_, row) in enumerate(qc.iterrows()):
            color = DISCOVERY_CONTROL if row.condition == 'Control' else DISCOVERY_CUMS
            ax.vlines(j, row[prefix + '_q05'], row[prefix + '_q95'], color=color, linewidth=.66)
            ax.scatter(j, row[prefix + '_median'], s=9, c=color, marker='o' if row.batch == 1 else 's', zorder=3)
        ax.set_xticks(range(len(sample_order)))
        ax.set_xticklabels(sample_order)
        ticks = [500, 2000, 8000] if prefix=='genes' else [1000, 10000, 60000]
        ax.set_yticks(ticks)
        ax.set_yticklabels(['{:g}k'.format(t/1000) if t>=1000 else str(t) for t in ticks])
        ax.tick_params(axis='y', which='minor', length=0)
    centred_key([('Batch 1', MUTED, 'o'), ('Batch 2', MUTED, 's')], .807, .020)

    for label in fig.findobj(match=mpl.text.Text):
        tag = label.get_gid() or ''
        if not tag.startswith('panel-'):
            label.set_fontproperties(regular)
            label.set_color('black')
            if tag == 'composition-percentage':
                label.set_fontsize(6.5)
                label.set_gid(None)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    gene_labels = marker_axis.get_xticklabels()
    clear_gap = renderer.points_to_pixels(1.0)
    for first, second in zip(gene_labels, gene_labels[1:]):
        while second.get_window_extent(renderer).x0 - first.get_window_extent(renderer).x1 < clear_gap:
            longest = max((first, second), key=lambda label: label.get_window_extent(renderer).width)
            longest.set_fontsize(longest.get_fontsize() - .25)
    return fig


def supplementary_1():
    fig = new_figure(131)
    study = '11_external_perturbation/data/'
    samples = read(study + 'module_scores.tsv')
    samples = samples[samples['set'] == 'shared_15']
    effects = read(study + 'module_contrasts.tsv')
    effects = effects[effects['set'] == 'shared_15'].set_index('comparison')
    subgroups = [('WT', 'C'), ('WT', 'TM'), ('KO', 'C'), ('KO', 'TM')]
    panel(fig, 'a', 'Shared module scores by cell type and genotype', .04, .945)
    for i, (cell, label) in enumerate([('astrocytes', 'Astrocytes'), ('neurons', 'Neurons')]):
        ax = fig.add_axes([.108 + i * .46, .584, .369, .253])
        ax.set_title(label, fontsize=7.3)
        for j, (genotype, treatment) in enumerate(subgroups):
            sub = samples[(samples.cell == cell) & (samples.genotype == genotype) & (samples.treatment == treatment)]
            assert len(sub) == 3
            mean_points(ax, sub.sort_values('replicate').tmm_mean_log2cpm, j,
                        CTRL if treatment == 'C' else STRESS, width=.16)
        ax.set_xlim(-.5, 3.5)
        ax.set_xticks(range(4))
        ax.set_xticklabels(['WT vehicle', 'WT TM', 'KO vehicle', 'KO TM'])
        ax.set_ylim(7.28, 9.68)
        ax.set_yticks([7.5, 8, 8.5, 9, 9.5])
        if i == 0:
            ax.set_ylabel(r'Mean $\log_2$ CPM')

    panel(fig, 'b', 'Change in tunicamycin response after PERK deletion', .04, .452)
    ax = fig.add_axes([.19, .131, .51, .237])
    categorical_y_axis(ax)
    ax.axvline(0, color=MUTED, lw=.62, linestyle=(0, (3, 3)))
    y_labels(ax, ['Astrocytes', 'Neurons'])
    ax.set_xlim(-1.13, .19)
    ax.set_xlabel(r'KO minus WT response ($\log_2$ CPM)')
    ax.text(1.04, 1.045, 'Holm P', transform=ax.transAxes, fontsize=6.5, color=MUTED)
    for i, contrast in enumerate(['astro_KO_minus_WT', 'neuron_KO_minus_WT']):
        r = effects.loc[contrast]
        ax.hlines(i - .13, r.low_95, r.high_95, color=STIM, linewidth=1.05)
        ax.scatter(r.effect_log2, i - .13, s=19, c=STIM, edgecolors='white', linewidths=.38, zorder=3)
        ax.scatter(r.effect_upperquartile, i + .13, s=19, c=MUTED, marker='s', zorder=3)
        for y, value in [(i - .13, r.holm_p), (i + .13, r.holm_p_upperquartile)]:
            ax.text(1.04, y, p_text(value), transform=ax.get_yaxis_transform(), fontsize=6.4, va='center')
    key(fig, [('TMM with 95% CI', STIM, 'o'), ('Upper-quartile estimate', MUTED, 's')], .17, .041)
    return fig


def supplementary_2():
    fig = new_figure(123)
    study = '14_in_vivo_interventions/data/'
    effects = read(study + 'module_effects.tsv')
    effects = effects[effects.study == 'GSE123027'].set_index(['set', 'comparison'])
    checks = read(study + 'GSE123027_leave_one_out.tsv')

    panel(fig, 'a', 'Sensitivity to removing one mouse', .04, .944)
    ax = fig.add_axes([.193, .251, .278, .568])
    categorical_y_axis(ax)
    y_labels(ax, ['155 genes · Stress', '155 genes · ECS', 'Shared 15 · Stress', 'Shared 15 · ECS'])
    ax.axvline(0, color=MUTED, lw=.65, linestyle=(0, (3, 3)))
    ax.set_xlim(-.20, .21)
    ax.set_xlabel(r'Difference in mean $\log_2$(count + 1)')
    contrasts = [('stress_vs_control', STRESS, 9), ('ect_in_stress', STIM, 11)]
    for i, name in enumerate(SET_LABELS):
        for j, (contrast, color, n) in enumerate(contrasts):
            y = i * 2 + j
            data = checks[(checks['set'] == name) & (checks.comparison == contrast)].sort_values('omitted_gsm')
            assert len(data) == n
            if contrast == 'ect_in_stress':
                assert (data.effect > 0).all()
            ax.scatter(data.effect, y + np.linspace(-.20, .20, n), s=12.5, c=color, alpha=.67, lw=0)
            ax.scatter(effects.loc[(name, contrast), 'effect'], y, s=24, c=INK, marker='D',
                       edgecolors='white', linewidths=.34, zorder=4)
    key(fig, [('Stress omission', STRESS, 'o'), ('ECS omission', STIM, 'o'), ('All mice', INK, 'D')], .068, .101)

    panel(fig, 'b', 'Fluoxetine groups by array position', .541, .944)
    ax = fig.add_axes([.576, .262, .373, .515])
    ax.set_axis_off()
    array = read(study + 'GSE84183_samples.tsv')
    slots = array.set_index(['array_row', 'array_col', 'slide'])['group'].unstack('slide')
    assert slots.shape == (8, 4) and (slots.nunique(axis=1) == 1).all()
    display = {'control': ('Control', CTRL, '#EDF2F5'), 'stress': ('Stress', STRESS, '#F7EEE9'),
               'stress_flx': ('Stress\n+ FLX', STIM, '#E8F2EF'), 'flx': ('FLX', '#6F669A', '#F1EEF4')}
    for (row, column), group in slots.iloc[:, 0].items():
        x, y = .133 + .209 * (column - 1), .640 - .391 * (row - 1)
        title, color, shade = display[group]
        box(ax, x, y, .194, .265, title, 'Column {}'.format(column), fill=shade)
    for row, y in [(1, .766), (2, .375)]:
        ax.text(.008, y, 'Row {}'.format(row), transform=ax.transAxes, ha='left', va='center', fontsize=6.2)
    ax.text(.55, .02, 'The same layout was used on each of four slides.', transform=ax.transAxes,
            ha='center', va='center', color=MUTED, fontsize=6.6)
    return fig


def save_figure(fig, number, submission_stem=None):
    output = SUBMISSION_OUTPUT if number < 6 else OUTPUT
    output.mkdir(parents=True, exist_ok=True)
    stem = output / ('figure_{}'.format(number) if number < 6 else 'figure_s{}'.format(number - 5))
    if number < 6:
        stem = submission_stem or stem.with_name(stem.name + '_arial')
        stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(stem.with_suffix('.pdf')), dpi=600)
    if number < 6:
        svg = BytesIO()
        fig.savefig(svg, dpi=600, format='svg')
        svg_data = svg.getvalue().replace(b'font-family:Arial;font-size:12px;font-style:normal;font-weight:900;',
                                          b"font-family:'Arial Black';font-size:12px;font-style:normal;font-weight:normal;")
        stem.with_suffix('.svg').write_bytes(svg_data)
    else:
        fig.savefig(str(stem.with_suffix('.svg')), dpi=600)
    with BytesIO() as tiff:
        fig.savefig(tiff, dpi=600, format='tiff')
        tiff.seek(0)
        with Image.open(tiff) as raster:
            rgb = raster.convert('RGB')
            rgb.save(str(stem.with_suffix('.tiff')), dpi=(600.0, 600.0), compression='tiff_lzw')
            if number < 6:
                rgb.save(str(stem.with_suffix('.png')), dpi=(600.0, 600.0))
                rgb.thumbnail((1350, 1350), Image.LANCZOS)
                rgb.save(str(stem.with_name(stem.name + '_preview').with_suffix('.png')))
    if number >= 6:
        fig.savefig(str(stem.with_suffix('.png')), dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('figures', nargs='*', type=int)
    requested = parser.parse_args().figures or [1, 2, 3, 4, 5]
    builders = {1: figure_1, 2: figure_2, 3: figure_3, 4: figure_4, 5: figure_5,
                6: supplementary_1, 7: supplementary_2}
    if any(number not in builders for number in requested):
        parser.error('Choose a figure with an available builder.')
    check_inputs()
    for number in requested:
        save_figure(builders[number](), number)
        label = str(number) if number < 6 else 'S{}'.format(number - 5)
        print('Exported figure {}'.format(label))


if __name__ == '__main__':
    main()
