"""Render Supplementary Figures S1–S5 with the manuscript's Python figure styles."""

import argparse

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from make_figures import (
    HERE, DISCOVERY_CONTROL as CTRL, DISCOVERY_CUMS as STRESS,
    DISCOVERY_ACCENT as STIM, INK, MUTED, GROUPS,
    arrow, box, forest, matched_reference_effects, new_figure, discovery_panel, format_main_figure, save_figure, read,
)


OUT = HERE / 'figures' / 'supplement_revision'
BLUE = '#31577A'
GOLD = '#A56B18'
REFERENCE = '#A9BBC8'
PALE = '#F2F5F6'
ATLAS = {
    '016 CA1-ProS Glut': 'CA1–ProS',
    '017 CA3 Glut': 'CA3',
    '037 DG Glut': 'DG',
    '319 Astro-TE NN': 'Astro-TE',
    '326 OPC NN': 'OPC',
    '327 Oligo NN': 'Oligo',
    '333 Endo NN': 'Endothelial',
    '334 Microglia NN': 'Microglia',
}
REGIONS = ['016 CA1-ProS Glut', '017 CA3 Glut', '037 DG Glut']
REGION_COLORS = [BLUE, STIM, STRESS]
SAMPLES = ['C1', 'C2', 'C3', 'M1', 'M2', 'M3']
DEEP = '16_module_deepening/'
VK = '05_virtual_knockout/shared15_pilot/'
CELLS = ['astrocyte_primary', 'mature_oligodendrocyte_comparator']
GENES = ['Pdia3', 'Hsp90b1', 'Dnajc3', 'Hspa5', 'Fkbp5']
RUNS = ['main{:02d}'.format(i) for i in range(1, 6)]


def discrete_labels(ax, labels, axis='x', rotation=0):
    if axis == 'x':
        ax.set_xticks(np.arange(len(labels)))
        ax.set_xticklabels(labels, rotation=rotation, ha='right' if rotation else 'center')
    else:
        ax.set_yticks(np.arange(len(labels)))
        ax.set_yticklabels(labels)


def matrix_plot(ax, values, xlabels, ylabels, colors, norm, formatter):
    cmap = colors
    ax.imshow(np.ma.masked_invalid(values), aspect='auto', cmap=cmap, norm=norm,
              interpolation='none')
    discrete_labels(ax, xlabels)
    discrete_labels(ax, ylabels, 'y')
    ax.tick_params(axis='both', length=0, pad=2.8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for (i, j), number in np.ndenumerate(values):
        if not np.isfinite(number):
            label = 'NA'
        else:
            label = formatter(number)
        ax.text(j, i, label, ha='center', va='center', gid='compact-text')



def ramp(name, start, end):
    cmap = LinearSegmentedColormap.from_list(name, [start, end])
    cmap.set_bad('#E3E7EB')
    return cmap


def s1_atlas():
    mapping = read('09_atlas_programs/data/allen_mapping_by_sample.tsv')
    mapping = mapping[mapping.threshold.eq(.8)].copy()
    mapping['display'] = mapping['subclass'].map(ATLAS)
    mapping.loc[mapping.subclass.eq('below_cutoff'), 'display'] = 'Below cutoff'
    selected = ['Astro-TE', 'Oligo', 'CA1–ProS', 'CA3', 'DG', 'Other', 'Below cutoff']
    mapping['display'] = mapping.display.where(mapping.display.isin(selected), 'Other')
    aggregate = mapping.groupby(['original_lineage', 'display']).nuclei.sum().unstack(fill_value=0)
    assert np.array_equal(aggregate.sum(axis=1).values,
                          mapping.groupby('original_lineage').apply(
                              lambda z: z.drop_duplicates('sample').total.sum()).values)
    proportions = aggregate.div(aggregate.sum(axis=1), axis=0).reindex(
        index=GROUPS, columns=selected).fillna(0)
    effects = read('09_atlas_programs/data/allen_subclass_effects.tsv')
    effects = effects[effects.set_size.eq(15)]
    chosen = effects[effects.threshold.eq(.8)].set_index('subclass').reindex(list(ATLAS))
    assert not chosen.beta.isnull().any()

    fig = new_figure(139)
    discovery_panel(fig, 'a', .017, .978)
    a = fig.add_axes([.157, .585, .368, .280])
    matrix_plot(a, 100 * proportions.values,
                ['Astro-\nTE', 'Oligo', 'CA1–\nProS', 'CA3', 'DG', 'Other', 'Below\ncutoff'],
                ['Astrocytes', 'Mature OLs', 'Exc. neurons', 'Unresolved'],
                ramp('mapping', '#FFFFFF', '#94B3CC'), Normalize(0, 100), lambda v: '{:.0f}'.format(v))
    a.set_xlabel('Share of nuclei within original group (%)', labelpad=5)

    discovery_panel(fig, 'b', .557, .978)
    b = fig.add_axes([.633, .575, .324, .305])
    libraries = read('09_atlas_programs/data/allen_pseudobulk_libraries.tsv')
    libraries = libraries[libraries.threshold.eq(.8) & libraries.subclass.isin(REGIONS)]
    count = (libraries.groupby(['sample', 'subclass']).nuclei.sum()
             .unstack().reindex(index=SAMPLES, columns=REGIONS))
    assert count.notnull().all().all() and count['037 DG Glut'].sum() == 13653
    for dx, name, color, marker in zip([-.19, 0, .19], REGIONS, REGION_COLORS, ['o', 's', '^']):
        positions = np.arange(6) + dx
        b.scatter(positions, count[name].values, s=19, color=color, marker=marker,
                  linewidths=.4, edgecolors='white', label=ATLAS[name])
    discrete_labels(b, SAMPLES)
    b.set_yscale('log')
    b.set_ylabel('Nuclei (log scale)')
    b.set_xlim(-.5, 5.5)
    b.axvline(2.5, color=REFERENCE, linewidth=.6)
    b.legend(loc='upper center', bbox_to_anchor=(.5, 1.21), ncol=3, handletextpad=.3,
             columnspacing=.9)

    discovery_panel(fig, 'c', .017, .466)
    c = fig.add_axes([.152, .108, .303, .289])
    labels = [ATLAS[k] for k in chosen.index]
    colors = [STRESS if i in REGIONS else CTRL for i in chosen.index]
    forest(c, chosen.beta, chosen.lo, chosen.hi, labels, colors, (-1.85, 2.0),
           'CUMS − control (mean z-score)',
           ['{:.3g}'.format(v) for v in chosen.holm_p])
    c.text(1.03, 1.018, 'Holm P', transform=c.transAxes, fontsize=6.1)

    discovery_panel(fig, 'd', .557, .466)
    d = fig.add_axes([.638, .111, .314, .277])
    for name, col, marker in zip(REGIONS, REGION_COLORS, ['o', 's', '^']):
        z = effects[effects.subclass.eq(name)].sort_values('threshold')
        center = z.beta[z.threshold.eq(.8)].iloc[0]
        d.plot(z.threshold, z.beta - center, color=col, marker=marker, markersize=3.5,
               linewidth=1, label=ATLAS[name])
    d.axhline(0, color=MUTED, linewidth=.6, linestyle=':')
    d.set_xticks([.7, .8, .9])
    d.set_xlim(.68, .92)
    d.set_xlabel('Minimum bootstrap support')
    d.set_ylabel('Effect change from 0.80\n(mean z-score)')
    d.legend(loc='lower center', bbox_to_anchor=(.5, 1.01), ncol=3, handletextpad=.3,
             columnspacing=.9)
    return fig


def s2_deletion():
    raw = read(DEEP + 'deletion_effects.tsv')
    scales = ['six_lineage_reference_z', 'annotation_specific_z', 'TMM', 'log2_count_plus_1']
    x = raw[raw.scale.isin(scales)].copy()
    contexts = GROUPS + ['allen_dg_glut_0.80', 'original_cluster_1',
                        'astro_WT', 'neuron_WT', 'ect_in_stress']
    labels = ['Astro', 'Mature OL', 'Exc.', 'Unres.', 'DG atlas', 'DG orig.',
              'Astro TM', 'Neuron TM', 'ECS']
    individual = x[x.genes.eq(14)].copy()
    individual['gene'] = individual.scenario.str.slice(5)
    values = individual.pivot(index='gene', columns='context', values='retained_percent')
    values = values.sort_index().reindex(columns=contexts)
    assert values.shape == (15, 9) and not values.isnull().any().any()

    fig = new_figure(142)
    discovery_panel(fig, 'a', .017, .978)
    a = fig.add_axes([.113, .197, .432, .683])
    matrix_plot(a, values.values, labels, values.index.tolist(),
                LinearSegmentedColormap.from_list('retention', ['#8CAFCB', '#F9FAFA', '#D0A487']), Normalize(80, 120),
                lambda v: '{:.0f}'.format(v))
    a.set_xticklabels(labels, fontsize=5.9, rotation=52, ha='right')
    for row in a.get_yticklabels():
        row.set_fontstyle('italic')
    for sep in [3.5, 5.5]:
        a.axvline(sep, color='white', linewidth=1.5)
    bar = fig.add_axes([.152, .075, .333, .018])
    cb = fig.colorbar(a.images[0], cax=bar, orientation='horizontal', ticks=[80, 90, 100, 110, 120])
    cb.set_label('Effect retained (%)')

    discovery_panel(fig, 'b', .568, .978)
    b = fig.add_axes([.667, .576, .285, .295])
    named = x[x.scenario.eq('omit_Fkbp5_and_Pdia3')].set_index('context')
    v = named.loc[GROUPS, 'retained_percent'].values
    b.barh(np.arange(4), v - 80, left=80, height=.52, color=[STRESS, CTRL, CTRL, CTRL])
    for i, number in enumerate(v):
        b.text(number + .45, i, '{:.1f}%'.format(number), va='center', fontsize=6.1,
               bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': 0.5}, zorder=4)
    discrete_labels(b, ['Astrocytes', 'Mature OLs', 'Exc. neurons', 'Unresolved'], 'y')
    b.set_ylim(3.65, -.65)
    b.set_xlim(80, 105)
    b.set_xticks([80, 85, 90, 95, 100])
    b.axvline(100, color=MUTED, linewidth=.65, linestyle=':')
    b.set_xlabel('Effect retained (%)')

    discovery_panel(fig, 'c', .568, .456)
    c = fig.add_axes([.667, .138, .285, .246])
    tests = contexts[-3:]
    v = values.loc['Hspa5', tests].values
    for row, (number, color, marker) in enumerate(zip(v, [BLUE, STRESS, STIM], ['o', 's', '^'])):
        c.hlines(row, number, 100, linewidth=1, color=REFERENCE)
        c.scatter(number, row, color=color, s=24, marker=marker, zorder=3)
        c.scatter(100, row, color='white', edgecolors=MUTED, s=19, linewidths=.65, zorder=3)
        c.text(number - .65, row + .24, '{:.1f}%'.format(number), ha='right', va='center', fontsize=6.2)
    discrete_labels(c, ['Astro TM', 'Neuron TM', 'ECS'], 'y')
    c.set_ylim(2.53, -.58)
    c.set_xlim(77, 103)
    c.set_xticks([80, 85, 90, 95, 100])
    c.set_xlabel('Effect retained (%)')
    return fig


def s3_matched():
    metrics = read(DEEP + 'matched_comparisons.tsv')
    labels = ['astro_WT', 'neuron_WT', 'ect_in_stress']
    culture = read('11_external_perturbation/data/module_gene_effects.tsv')
    ect = read('14_in_vivo_interventions/data/GSE123027_gene_effects.tsv')
    primary = metrics[metrics.analysis.eq('primary') & metrics.log2_caliper.eq(1)].set_index('context')
    scores = [matched_reference_effects(label, source)[0]
              for label, source in zip(labels, [culture, culture, ect])]
    observed = primary.loc[labels, 'observed'].values
    assert all(value > distribution.max() for value, distribution in zip(observed, scores))

    fig = new_figure(130)
    pos = [[.084, .557, .225, .300], [.409, .557, .217, .300], [.737, .557, .215, .300]]
    title_x = [.017, .354, .681]
    axes = []
    for i in range(3):
        discovery_panel(fig, 'abc'[i], title_x[i], .970)
        ax = fig.add_axes(pos[i])
        axes.append(ax)
        ax.axvline(observed[i], color=STRESS, linestyle='--', linewidth=1.05, zorder=4)
        ax.text(.98, 1.06, 'Module {:.3f}'.format(observed[i]), transform=ax.transAxes,
                ha='right', fontsize=6.2)
    a, b, c = axes
    a.hist(scores[0], bins=35, color=REFERENCE, edgecolor='white', linewidth=.25)
    a.set_xlabel(r'Mean effect (log$_2$ CPM)')
    a.set_ylabel('Matched sets (count)')
    a.set_xlim(-.36, 1.76)
    a.set_xticks([0, .5, 1, 1.5])
    x_values = np.r_[np.sort(scores[1]), 1.51]
    b.step(x_values, np.r_[np.arange(1, 10001) / 100, 100.], where='post',
           color=BLUE, linewidth=1.0)
    b.set_ylabel('Cumulative matched sets (%)')
    b.set_xlabel(r'Mean effect (log$_2$ CPM)')
    b.set_xlim(-.40, 1.51)
    b.set_xticks([0, .5, 1, 1.5])
    b.set_ylim(0, 104)
    b.set_yticks([0, 25, 50, 75, 100])
    vd = c.violinplot(scores[2], positions=[0.], vert=False, showextrema=False, widths=.62)
    for body in vd['bodies']:
        body.set_facecolor(REFERENCE)
        body.set_edgecolor(BLUE)
        body.set_alpha(.75)
    q025, median, q975 = np.quantile(scores[2], [.025, .5, .975])
    c.hlines(0, q025, q975, color=BLUE, linewidth=1.2)
    c.scatter(median, 0, color=BLUE, s=17, zorder=5)
    c.set_yticks([])
    c.spines['left'].set_visible(False)
    c.set_ylim(-.5, .5)
    c.set_xlim(-.07, .18)
    c.set_xticks([-.05, 0, .05, .10, .15])
    c.set_xlabel(r'Mean effect (log$_2$[count + 1])')

    discovery_panel(fig, 'd', .017, .423)
    low = metrics[metrics.log2_caliper.eq(.75)].set_index(['context', 'analysis'])
    conditions = ['Primary matching', 'Narrower expression caliper',
                  'Balanced baseline mean', 'Alternate expression scale',
                  'Hspa5 and matched gene omitted']
    a_keys = ['upperquartile', 'upperquartile', 'log2_count_plus_2']
    cells = []
    for label, alt in zip(labels, a_keys):
        cells.append([primary.loc[label], low.loc[(label, 'primary')],
                      low.loc[(label, 'balanced_baseline_mean')],
                      metrics[(metrics.context.eq(label)) & (metrics.log2_caliper.eq(1)) &
                              (metrics.analysis.eq(alt))].iloc[0],
                      low.loc[(label, 'omit_Hspa5_in_targets_and_references')]])
    d = fig.add_axes([.341, .092, .622, .255])
    d.set_xlim(0, 3)
    d.set_ylim(5, 0)
    d.set_axis_off()
    for i, title in enumerate(conditions):
        d.text(-.075, i + .5, title, ha='right', va='center', fontsize=6.4)
    for j, (series, name) in enumerate(zip(cells, ['Astrocytes · TM', 'Neurons · TM', 'Hippocampus · ECS'])):
        d.text(j + .5, -.22, name, ha='center', fontsize=6.4, fontweight='bold')
        for i, row in enumerate(series):
            hits = int(round(row.empirical_upper_tail * (row.draws + 1) - 1))
            d.add_patch(Rectangle((j + .016, i + .035), .966, .929, linewidth=0,
                                  facecolor='#DCE8EC' if hits == 0 else '#F3E7D2'))
            d.text(j + .5, i + .5, '{:,} / {:,}'.format(hits, int(row.draws)),
                   ha='center', va='center', fontsize=6.4)
    return fig


def s4_external():
    fig = new_figure(139)
    discovery_panel(fig, 'a', .017, .978)
    a = fig.add_axes([.048, .667, .904, .216])
    a.set_axis_off()
    cohorts = [
        ('GSE151807', 'Chronic mild stress', 'Bulk microarray', '3 / 3 mice'),
        ('GSE125441', 'Unpredictable mild stress, 9 wk', 'Bulk RNA-seq', '8 / 8 mice'),
        ('GSE281404', 'Unpredictable mild stress, 4 wk', 'Bulk RNA-seq', '4/4 male, 6/6 female'),
        ('GSE292239', 'Chronic restraint at baseline', 'Single-nucleus RNA-seq', '3 / 3 mice at baseline'),
    ]
    xs = [.015, .190, .547, .777]
    for x, header in zip(xs, ['Cohort', 'Stress exposure', 'Assay', 'Control / stress']):
        a.text(x, .91, header, transform=a.transAxes, fontsize=6.7, fontweight='bold', va='center')
    for i, row in enumerate(cohorts):
        y = .74 - .174 * i
        a.add_patch(Rectangle((0, y - .077), 1, .154, transform=a.transAxes,
                              facecolor=PALE if i % 2 == 0 else 'white', linewidth=0))
        for x, val in zip(xs, row):
            a.text(x, y, val, transform=a.transAxes, fontsize=6.5, va='center')

    discovery_panel(fig, 'b', .017, .625)
    b = fig.add_axes([.160, .398, .282, .159])
    bulk = read('07_protein_folding_scope/data/external_effects_shared_core.tsv')
    bulk = bulk[bulk.cohort.isin(['GSE125441', 'GSE281404'])]
    audit = read('15_manuscript/external_mouse_comparisons.tsv')
    r = audit[audit.study.eq('GSE151807') & audit['set'].eq('shared_15')].iloc[0]
    effect = [r.estimate] + bulk.beta.tolist()
    lo = [r.CI_95_low] + bulk.ci_low.tolist()
    hi = [r.CI_95_high] + bulk.ci_high.tolist()
    forest(b, effect, lo, hi, ['GSE151807', 'GSE125441', 'GSE281404 · M', 'GSE281404 · F'],
           [CTRL, CTRL, STIM, STIM], (-1.67, 1.72), 'Stress − control (mean z-score)')
    b.set_xticks([-1.5, -.75, 0, .75, 1.5])

    discovery_panel(fig, 'c', .524, .625)
    c = fig.add_axes([.606, .398, .330, .160])
    rows = read('08_public_replication/data/gse292239_dg_ca3_scores.tsv')
    rows = rows[rows['set'].eq('shared_15') & rows.timepoint.eq('Control')]
    wide = rows.set_index(['condition', 'sample_id', 'lineage']).score.unstack('lineage')
    ordered = wide.loc[:, ['DG', 'ventral_CA3']]
    assert ordered.shape == (6, 2) and not ordered.isnull().any().any()
    for cond, step, clr, marker in [('Handling', -.08, CTRL, 'o'), ('Restraint', .08, STRESS, '^')]:
        for v in ordered.loc[cond].values:
            c.plot(np.array([0, 1]) + step, v, color=clr, marker=marker, markersize=3.4,
                   alpha=.76, linewidth=.82)
    discrete_labels(c, ['Dentate gyrus', 'Ventral CA3'])
    c.set_xlim(-.33, 1.33)
    c.set_ylabel('Module score (mean z-score)')
    c.legend(handles=[Line2D([0], [0], color=CTRL, marker='o', label='Handling', markersize=3.4),
                      Line2D([0], [0], color=STRESS, marker='^', label='Restraint', markersize=3.4)],
             bbox_to_anchor=(.50, 1.24), loc='upper center', ncol=2, handletextpad=.45)

    discovery_panel(fig, 'd', .017, .294)
    d = fig.add_axes([.320, .076, .628, .154])
    layout = read('14_in_vivo_interventions/data/GSE84183_samples.tsv')
    positions = layout[['array_row', 'array_col', 'group']].drop_duplicates()
    assert len(positions) == 8 and layout.groupby('slide').size().eq(8).all()
    group_names = {'control': 'Control', 'stress': 'Stress', 'stress_flx': 'Stress + FLX',
                   'flx': 'FLX'}
    fills = {'control': '#E2EAF0', 'stress': '#F2DED2', 'stress_flx': '#D6EBE7', 'flx': '#E9E3EF'}
    for row in positions.itertuples(index=False):
        x0, y0 = row.array_col - 1, row.array_row - 1
        d.add_patch(Rectangle((x0 + .04, y0 + .06), .92, .88, facecolor=fills[row.group],
                              edgecolor='white', linewidth=.5))
        d.text(x0 + .5, y0 + .5, group_names[row.group], ha='center', va='center', fontsize=6.4)
    d.set_xlim(0, 4)
    d.set_ylim(2, 0)
    d.set_axis_off()
    for i in range(4):
        d.text(i + .5, -.17, 'Column {}'.format(i + 1), ha='center', fontsize=6.1)
    for i in range(2):
        d.text(-.10, i + .5, 'Row {}'.format(i + 1), ha='right', va='center', fontsize=6.1)
    fig.text(.041, .143, 'GSE84183\nFour slides', va='center')
    return fig


def knockout_candidates(cell):
    data = read(VK + cell + '_scores.tsv')
    data = data[data.role.eq('candidate')].copy()
    assert len(data) == 25 and not data.duplicated(['candidate', 'run_id']).any()
    data['percentile'] = 100 * data.score_percentile
    assert data.percentile.isnull().equals(data.reference_n.lt(19))
    return data


def s5_knockout():
    ast, oli = [knockout_candidates(cell) for cell in CELLS]
    fig = new_figure(139)
    discovery_panel(fig, 'a', .017, .978)
    a = fig.add_axes([.045, .711, .904, .168])
    a.set_axis_off()
    box(a, .018, .118, .273, .737, '5 networks per cell type',
        '3 mice · 250 nuclei per mouse', PALE)
    box(a, .366, .118, .269, .737, 'Simulate knockouts',
        'Match expression, detection\nand outgoing strength', PALE)
    box(a, .714, .118, .269, .737, 'Score remaining 14 genes',
        'Compare perturbation with\nup to 24 matched genes', PALE)
    arrow(a, (.298, .49), (.357, .49))
    arrow(a, (.641, .49), (.706, .49))

    discovery_panel(fig, 'b', .017, .642)
    b = fig.add_axes([.139, .127, .326, .432])
    matrix = ast.pivot(index='candidate', columns='run_id', values='percentile').loc[GENES, RUNS]
    for i, (gene, r) in enumerate(matrix.iterrows()):
        values = r.values
        b.scatter(values, i + np.array([-.16, -.08, 0, .08, .16]), s=18,
                  color=STIM if gene == 'Pdia3' else CTRL, alpha=.86, edgecolors='white',
                  linewidths=.25, zorder=3)
        b.scatter(np.median(values), i, s=31, marker='D', facecolors='white',
                  edgecolors=INK, linewidths=.8, zorder=4)
    discrete_labels(b, GENES, 'y')
    for item in b.get_yticklabels():
        item.set_fontstyle('italic')
    b.set_ylim(4.65, -.65)
    b.set_xlim(0, 102)
    b.set_xticks([0, 25, 50, 75, 100])
    b.axvline(90, color=MUTED, linewidth=.7, linestyle='--')
    b.set_xlabel('Matched-reference percentile')
    fig.text(.139, .043, 'Open diamond, median\nDashed line, 90th percentile', va='center')

    discovery_panel(fig, 'c', .528, .642)
    c = fig.add_axes([.652, .339, .300, .239])
    matrix = oli.pivot(index='candidate', columns='run_id', values='percentile').loc[GENES, RUNS]
    matrix_plot(c, matrix.values, ['01', '02', '03', '04', '05'], GENES,
                ramp('ranking', '#FFFFFF', '#94B3CC'), Normalize(0, 100), lambda v: '{:.0f}'.format(v))
    for item in c.get_yticklabels():
        item.set_fontstyle('italic')
    c.set_xlabel('Network run')

    discovery_panel(fig, 'd', .528, .256)
    d = fig.add_axes([.653, .103, .295, .110])
    r = oli[oli.candidate.eq('Pdia3')].set_index('run_id').loc[RUNS, 'reference_n'].values
    d.bar(np.arange(5), r, width=.52, color=[CTRL if v >= 19 else GOLD for v in r])
    d.axhline(19, color=MUTED, linewidth=.65, linestyle='--')
    discrete_labels(d, ['01', '02', '03', '04', '05'])
    d.set_ylim(0, 26)
    d.set_yticks([0, 10, 19])
    d.set_ylabel('References (count)')
    d.set_xlabel('Network run')
    return fig


def export(fig, number):
    stem = OUT / 'figure_s{}_arial'.format(number)
    save_figure(format_main_figure(fig), number, submission_stem=stem)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('figures', metavar='N', type=int, nargs='*')
    args = cli.parse_args()
    figures = [s1_atlas, s2_deletion, s3_matched, s4_external, s5_knockout]
    if any(n not in range(1, 6) for n in args.figures):
        cli.error('Select supplementary figures 1–5.')
    for ordinal in (args.figures or range(1, 6)):
        export(figures[ordinal - 1](), ordinal)
        print('Exported Supplementary Figure S{}'.format(ordinal), flush=True)
