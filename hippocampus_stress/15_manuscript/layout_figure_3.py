"""Figure 3, with paired rows below the heatmaps and independent right-hand legends."""
from pathlib import Path

import make_figures as src
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

W, H = 183., 187.
LEFT, RIGHT = 19., 118.
END = H * (1 - .509)  # Preserve the aligned lower edges of b and c.
ROWS = ((99., 117.), (129., 147.), (159., 177.))
RIGHT_EDGE, RIGHT_KEY = 161.7, 166.5


def position(ax, left, top, right, bottom):
    """Place the plot rectangle using millimetres from the top left."""
    ax.set_position((left / W, 1 - bottom / H, (right-left) / W, (bottom-top) / H))


def mark(label, color, symbol, size=4.1):
    return Line2D([], [], linestyle='none', marker=symbol, markersize=size,
                  color=color, markeredgewidth=0, label=label)


def legend(ax, handles, x, y, spacing=.72, size=7.5):
    key = ax.legend(handles=handles, loc='center left', ncol=1,
                    bbox_to_anchor=(x/W, 1-y/H), bbox_transform=ax.figure.transFigure,
                    borderpad=0, borderaxespad=0, handletextpad=.40, labelspacing=spacing,
                    handlelength=.92, frameon=False, fontsize=size)
    for t in key.get_texts():
        t.set_color('black')
        t.set_linespacing(1.05)
    return key


def groups(ax, x, y):
    return legend(ax, [mark('Control', src.DISCOVERY_CONTROL, 'o'),
                       mark('CUMS', src.DISCOVERY_CUMS, '^')], x, y)


def space_mice(ax):
    """Spread each triplet within its category, retaining the original y values."""
    assert len(ax.collections) == 4 * 2 * 4
    for start in range(0, len(ax.collections), 4):
        *points, mean = ax.collections[start:start + 4]
        segment, = mean.get_segments()
        center = segment[:, 0].mean()
        category = round(center)
        center = category + (.19 if center > category else -.19)
        for pt, dx in zip(points, [-.11, 0, .11]):
            xy = pt.get_offsets().copy()
            xy[:, 0] = center + dx
            pt.set_offsets(xy)
        segment[:, 0] = [center - .15, center + .15]
        mean.set_segments([segment])


def layout():
    # Reuse all plotted data, estimates, intervals and significance values.
    fig = src.figure_3()
    a, b, scale, c, d1, d2, d3, e, f, g = fig.axes
    assert len(fig.legends) == 1 and len(b.texts) == 60 and len(c.collections) == 24
    fig.legends[0].remove()
    g.get_legend().remove()
    tag_positions = {'a': (3, 3.2), 'b': (3, 35), 'c': (97, 3.2), 'd': (3, ROWS[0][0]-4)}
    tag_positions.update({k: (97, top-4) for k, (top, _) in zip('efg', ROWS)})
    for t in fig.texts:
        if t.get_gid() in ['panel-'+k for k in tag_positions]:
            x, y = tag_positions[t.get_text()]
            t.set_position((x/W, 1-y/H))
        elif t.get_text().startswith('155-gene'):
            t.set_text(t.get_text().replace('-\n', '-'))
            t.set_position((37.35/W, 1-7.55/H))
            t.set_ha('center')

    # a. The two fills and their overlap are the actual colours in the diagram.
    position(a, LEFT, 10, 55.7, 32.1)
    for patch, x in zip(a.patches, [1/3, 2/3]):
        patch.center, patch.width, patch.height = (x, .5), 2/3, 1.
        patch.set_clip_on(False)
    for t, x in zip(a.texts[:3], [1/6, 1/2, 5/6]):
        t.set_position((x, .5))
    labels = [t.get_text() for t in a.texts[3:]]
    for t in list(a.texts[3:]):
        t.remove()
    fills = [src.np.array(p.get_facecolor()) for p in a.patches]
    def over(fg, bg):
        return fg[:3]*fg[3] + bg*(1-fg[3])
    colors = [over(fills[0], 1), over(fills[1], 1), over(fills[1], over(fills[0], 1))]
    legend(a, [Patch(color=col, linewidth=0, label=label) for col, label in zip(colors, labels)],
           58.0, 21.05, spacing=.95)

    # b and c have different row heights. Give each the complete gene index.
    position(b, LEFT, 41.4, 89.5, END)
    position(scale, 92.3, 48.8, 94.6, 87.4)
    scale.set_title(scale.get_title(loc='left'), loc='left', pad=8, fontsize=7.5, color='black')
    scale.collections[0].set_edgecolor('face')
    scale.collections[0].set_linewidth(.16)
    position(c, RIGHT, 10, RIGHT_EDGE, END)
    c.set_yticklabels([t.get_text() for t in b.get_yticklabels()], fontsize=7.5, color='black')
    legend(c, [mark('GO\nannotation', src.DISCOVERY_ACCENT, 's', 4.25)],
           163.7, (10+END)/2)

    # Each gene in d lines up with a separate panel across the central gutter.
    for ax, (top, bottom) in zip((d1, d2, d3), ROWS):
        position(ax, LEFT, top, 76.5, bottom)
        space_mice(ax)
        groups(ax, 80., (top+bottom)/2)

    top, bottom = ROWS[0]
    position(e, RIGHT, top, RIGHT_EDGE, bottom)
    e.texts[0].set_position((.5, 1.075))
    e.texts[0].set_ha('center')
    groups(e, RIGHT_KEY, (top+bottom)/2)

    # Reserve part of the f row for the two columns of statistics.
    top, bottom = ROWS[1]
    position(f, RIGHT, top, 141, bottom)
    for j, t in enumerate(f.texts):
        x = 149.4 if j % 2 == 0 else 161.0
        t.set_x((x-RIGHT)/(141.-RIGHT))
        if j < 2:
            t.set_y(1.075)
            t.set_va('bottom')
        t.set_ha('center')
    legend(f, [mark('Pathway', src.DISCOVERY_CONTROL, 'o'),
               mark('Module', src.DISCOVERY_CUMS, 'o')], RIGHT_KEY, (top+bottom)/2, spacing=1.45)

    top, bottom = ROWS[2]
    position(g, RIGHT, top, RIGHT_EDGE, bottom)
    key = legend(g, [mark('Observed', src.DISCOVERY_CONTROL, 'o'),
                     mark('Fixed', src.DISCOVERY_ACCENT, 'D')], RIGHT_KEY, (top+bottom)/2)
    key.set_title('Composition', prop=src.publication_fonts()[0])
    key.get_title().set_color('black')
    return fig


if __name__ == '__main__':
    src.check_inputs()
    src.save_figure(layout(), 3, Path(__file__).resolve().parent/'figures'/'figure_3_two_columns'/'Figure_3')
