"""Panel S5a. Schematic of repeated in-silico comparisons within the same mice.

The network uses symbolic positions and edges, not estimated regulatory links.
All 14 surrounding nodes represent the other scored module genes. The reference
icon shows the maximum pool size, not a particular run or a measured rank.
"""
import numpy as np
from matplotlib.patches import Circle, Ellipse, PathPatch, FancyArrowPatch
from matplotlib.path import Path
from matplotlib.colors import to_hex, to_rgb
import layout_figure_series as layout


def diagram(fig, colors):
    ax = fig.axes[0]
    assert ax.texts[0].get_text() == '5 networks per cell type'
    ax.clear()
    layout.place(ax, 0, 0, 183, 39)
    ax.set(xlim=(0, 183), ylim=(39, 0))
    ax.set_axis_off()
    navy, orange, teal = [colors[key] for key in ('main', 'contrast', 'accent')]

    def tint(col, value):
        return to_hex(1 + (np.array(to_rgb(col)) - 1) * value)

    def segment(xs, ys, col, lw=.65, zorder=1, **kwargs):
        ax.plot(xs, ys, lw=lw, color=col, solid_capstyle='round',
                solid_joinstyle='round', zorder=zorder, **kwargs)

    def disk(x, y, r, col, edge='none', width=.55):
        ax.add_patch(Circle((x, y), r, fc=col, ec=edge, lw=width, zorder=1))

    def mouse(cx, cy, scale):
        # Local coordinates put the back at the top and whiskers on the right.
        outline = '#663F39'
        coat = tint(orange, .71)
        pink = '#EDB8AB'
        def pt(x,y):
            return cx+x*scale, cy+y*scale
        def path(points, color, edge=outline, width=.5):
            vertices = [pt(x,y) for x,y in points]
            ax.add_patch(PathPatch(Path(vertices, [Path.MOVETO]+[Path.CURVE4]*(len(vertices)-1)),
                                   fc=color, ec=edge, lw=width, capstyle='round',
                                   joinstyle='round', zorder=1))
        def oval(x,y,w,h,fill,edge=outline,angle=0,width=.44):
            ax.add_patch(Ellipse(pt(x,y),w*scale,h*scale,angle=angle,fc=fill,ec=edge,lw=width,zorder=1))
        tail = [(-4.6,1.6), (-7.0,1.7),(-7.3,3.1),(-5.4,3.1),(-4.2,3.1),(-3.5,2.7),(-2.1,3.5)]
        path(tail,'none',outline,1.04)
        path(tail,'none',pink,.52)
        oval(-2.25,2.17,1.9,.55,pink)
        oval(2.68,2.09,1.35,.50,pink,angle=9)
        oval(3.12,-2.05,1.43,1.65,pink,angle=-16)
        path([(-4.94,1.6),(-5.12,-.64),(-3.60,-2.90),(-1.18,-2.90),
              (.06,-2.92),(1.30,-2.49),(2.04,-2.02),
              (3.68,-2.20),(4.52,-1.64),(5.87,-.57),
              (6.72,-.01),(5.88,.50),(4.96,.52),
              (4.21,.72),(3.42,.52),(2.91,1.08),
              (2.54,1.49),(2.91,1.78),(2.92,2.02),
              (2.20,2.39),(1.62,2.25),(1.36,1.67),
              (.26,1.96),(-.77,1.77),(-1.67,2.03),
              (-2.67,2.46),(-4.60,2.52),(-4.94,1.6)],coat)
        path([(-4.68,1.69),(-3.94,2.16),(-2.85,1.91),(-2.07,1.64),
              (-.69,1.34),(.88,1.78),(1.31,1.57),(-1.44,1.74),(-3.61,2.68),(-4.68,1.69)],
             '#BE643E','none',0)
        path([(-2.12,-.68),(-1.04,.05),(-1.24,1.61),(-2.13,1.89)],'none',outline,.43)
        path([(1.12,.80),(1.32,1.03),(1.27,1.54),(1.51,1.85)],'none',outline,.4)
        path([(2.94,-1.45),(2.66,-3.46),(.73,-3.35),(1.09,-1.88),
              (1.19,-1.37),(1.69,-.97),(2.24,-1.05)],pink,outline,.5)
        path([(1.55,-2.13),(1.79,-2.64),(2.43,-2.15),(2.44,-1.74)],'none','#AF675B',.37)
        oval(4.26,-.91,.52,.60,'#18293C','none')
        oval(4.32,-1.02,.15,.16,'white','none')
        oval(6.14,-.24,.56,.43,outline,'none')
        for j in range(2):
            path([(5.28,.10),(5.70,.13),(6.10,.27+j*.22),(6.54,.42+j*.48)],'none',outline,.30)

    def network(cx,cy,ko):
        # Same topology on either side of the intervention, with the hub disabled.
        loc = np.array([(-12.4,-.65),(-9.55,-5.1),(-3.6,-6.65),(3.45,-6.34),
                        (9.15,-4.8),(12.30,.2),(8.30,5.20),(2.10,6.52),
                        (-5.04,6.04),(-10.55,3.73),(-5.97,-1.63),(0.20,-3.92),
                        (6.42,.13),(-2.18,3.02)])
        loc += [cx,cy]
        assert len(loc)==14
        edges=[(0,1),(0,9),(0,10),(1,2),(1,10),(2,10),(2,11),(3,11),(3,4),
               (3,12),(4,12),(4,5),(5,12),(5,6),(6,12),(6,7),(7,12),(7,13),
               (8,13),(8,9),(8,10),(9,10),(10,11),(10,13),(11,12)]
        for i,j in edges:
            segment(*loc[[i,j]].T, tint(navy,.47),.63,zorder=.8)
        for i in (2,10,11,4,12,6,7,13,8):
            x,y = loc[i]
            if ko:
                start=np.array([cx,cy])*.53+loc[i]*.47
                segment([start[0],x],[start[1],y], tint(orange,.64), .64, zorder=.8, linestyle=(0,(1.2,1.8)))
            else:
                segment([cx,x],[cy,y],tint(orange,.78),.72,zorder=.8)
        for i,(x,y) in enumerate(loc):
            r=1.11 if i>=10 else .89
            col=teal if ko else navy
            disk(x,y,r+.13,'white')
            disk(x,y,r,col if i>=10 else tint(col,.68),col,.48)
        disk(cx,cy,2.22,'white')
        if ko:
            disk(cx,cy,1.98,tint(orange,.06),orange,.83)
            for sign in [-1,1]:
                segment([cx-.91,cx+.91],[cy-.91*sign,cy+.91*sign],orange,1.3)
        else:
            disk(cx,cy,1.95,tint(orange,.20),orange,.55)
            disk(cx,cy,1.30,orange)

    def references(cx,cy):
        # A magnified DNA motif indicates matching. The array is deliberately
        # unordered, so the schematic cannot be read as an extra result.
        for row in range(4):
            for col in range(6):
                x=cx-11.7+col*3.0
                y=cy+(row-1.5)*3.08
                disk(x,y,1.04,tint(navy,.24),tint(navy,.86),.59)
                disk(x,y,.39,navy)
        x,y=cx+4.72,cy-.95
        segment([x+3.2,x+8.92],[y+3.2,y+8.92],navy,3.65)
        segment([x+4.83,x+8.92],[y+4.83,y+8.92],teal,2.08)
        disk(x,y,6.29,'white')
        disk(x,y,5.86,tint(teal,.055),navy,1.10)
        disk(x,y,5.19,'white',tint(teal,.49),.49)
        t=np.linspace(-3.89,3.89,160)
        for v in np.arange(-3.52,3.66,.86):
            r=1.88*np.cos(v*.78)
            segment([x-r,x+r],[y+v,y+v],tint(navy,.48),.59)
        for s,col in [(1,teal),(-1,navy)]:
            segment(x+s*1.88*np.cos(t*.78),y+t,col,1.04)

    centers=[25.5,69.5,113.5,157.5]
    cy=12.04
    mouse(25.3,cy-4.13,1.08)
    mouse(17.99,cy+3.14,1.08)
    mouse(33.05,cy+3.14,1.08)
    network(centers[1],cy,False)
    network(centers[2],cy,True)
    references(centers[3],cy)
    for x in [47.5,91.5,135.5]:
        ax.add_patch(FancyArrowPatch((x-5.55,cy),(x+5.55,cy),shrinkA=0,shrinkB=0,
                    arrowstyle='->',mutation_scale=8.8,lw=.94,color='#586B7A'))
    labels=[('3 CUMS mice','250 nuclei per mouse'),
            ('5 networks per cell type','Astrocytes or mature OLs'),
            ('Virtual knockout','Score the other 14 genes'),
            ('Rank the perturbation score','Up to 24 matched genes')]
    for x,(title,note) in zip(centers,labels):
        layout.text(fig,x,24.05,title,7.5)
        layout.text(fig,x,28.53,note,7.15)
    note=layout.text(fig,91.5,35.23,
        'Reference genes were matched for mean expression, detection frequency and outgoing edge strength.',7.06)
    note.set_color('#394D60')
    for x1,x2 in [(10,32.7),(150.3,173)]:
        segment([x1,x2],[35.22,35.22],tint(navy,.3),.55)
