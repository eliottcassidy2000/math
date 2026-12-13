"""Draw the exact staircase cover from the decoded half-gap array."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
import numpy as np

from gilbreath_nested_staircases import best_cover, photo, unit_slope, sharp_slope
from gilbreath_photo_decoder import read_palette

INK = "#132d3a"
TEAL = "#00746f"
PLUM = "#69469a"
RED = "#bb3528"
ORANGE = "#fa8a2e"
MUTED = "#526572"
PAPER = "#faf9f5"


def outline(a, b):
    vertices = [(a-.5, -.5), (b-.5, -.5)]
    for t in range(b-a):
        vertices.extend(((b-.5-t, t+.5), (b-1.5-t, t+.5)))
    return vertices


def show_board(ax, rows, cover, width, depth, sharp, overview=False):
    base = np.full((depth, width), -1, dtype=int)
    for t,row in enumerate(rows[:depth]):
        for x,cell in enumerate(row[:width]):
            base[t,x] = {"0":0, "1":1, "+":2}[cell]
    ax.imshow(base, cmap=ListedColormap(["#efece3", "#ced7da", "#ffffff", ORANGE]),
              vmin=-1, vmax=2, interpolation="none", origin="upper")
    if not overview:
        for x in range(width):
            ax.axvline(x-.5, lw=.25, c="#aebfc0", zorder=1)
        for t in range(depth):
            ax.axhline(t-.5, lw=.25, c="#aebfc0", zorder=1)
    ax.add_patch(Rectangle((-1.5,-.5), 1, depth, fc=RED, ec="none"))
    if not overview:
        for t in range(depth):
            ax.text(-1, t, "1", color="white", fontsize=8, weight="bold", ha="center", va="center")
    for a,b in cover:
        if a >= width:
            continue
        focus = 21 <= a <= 24
        ax.add_patch(Polygon(outline(a,b), closed=True, fill=False,
                             edgecolor=INK if focus else TEAL,
                             lw=1.25 if focus and not overview else .84, joinstyle="miter"))
    t = np.arange(depth)
    x = np.maximum(1, 3*t) if sharp else t+1
    ax.step(np.r_[x-.5, x[-1]-.5], np.arange(depth+1)-.5, where="post",
            color=PLUM, lw=1.6 if overview else 2.1, zorder=5)
    if not overview:
        for i,tick in ((21,7), (24,8)):
            ax.plot(i, tick, "o", ms=4.6, mec="white", mfc=INK, mew=.7, zorder=6)
        if sharp:
            ax.annotate("21, 7", xy=(21,7), xytext=(16.5,10.5), ha="center",
                        arrowprops=dict(arrowstyle="-", color=INK), fontsize=9, color=INK,
                        bbox=dict(fc="white", ec="none", pad=1))
            ax.annotate("24, 8", xy=(24,8), xytext=(24,12.1), ha="center",
                        arrowprops=dict(arrowstyle="-", color=INK), fontsize=9, color=INK,
                        bbox=dict(fc="white", ec="none", pad=1))
    ax.set(xlim=(-1.5,width-.5), ylim=(depth-.5,-.62), aspect="equal",
           xticks=range(0,width,10 if overview else 5), yticks=range(0,depth,4 if overview else 3))
    ax.tick_params(labelsize=9, colors=MUTED, length=0, pad=4)
    for side in ax.spines.values():
        side.set_visible(False)


def main():
    rows = read_palette(None)
    orange, targets, _ = photo()
    unit,_ = best_cover(targets,unit_slope)
    sharp,_ = best_cover(targets,sharp_slope)
    assert set(sharp)-set(unit) == {(21,29), (22,30), (23,31), (24,33)}
    assert set(unit)-set(sharp) == {(21,33)}
    fig = plt.figure(figsize=(15, 8.4), facecolor=PAPER)
    fig.text(.047,.937,"The two staircases in the prime-gap array", color=INK, weight="bold", fontsize=22)
    fig.text(.047,.888,"Each small staircase covers the inputs of its deepest cell. The outer boundary limits how far left each piece may reach.",
             color=MUTED, fontsize=12)
    legend = [Line2D([],[],color=c,lw=3,label=label) for c,label in
              ((RED,"Leading ones"),(ORANGE,"Gap difference ≥ 4"),(TEAL,"Cover"),(PLUM,"Outer boundary"))]
    fig.legend(handles=legend,loc="upper left",bbox_to_anchor=(.04,.856),frameon=False,
               fontsize=11,ncol=4,labelcolor=INK)
    fig.text(.047,.743,f"All {len(orange)} orange cells  ·  Minimum total area under the sharper boundary",weight="bold",color=INK,fontsize=13)
    top = fig.add_axes((.048,.516,.916,.20))
    show_board(top,rows,sharp,166,18,True,True)
    fig.text(.047,.484,"Columns run from left to right. Depth increases downward. The last seven top positions lie beyond the visible crop.",
             color=MUTED,fontsize=10.5)
    for left,cover,is_sharp,title,subtitle in [
        (.048,unit,False,"Unit slope    x > t","One 12-cell base spans this cluster. Its area is 78."),
        (.527,sharp,True,"Triple slope    x ≥ 3t,  x > 0","Four bases of lengths 8, 8, 8 and 9 have total area 153.")]:
        fig.text(left,.414,title,weight="bold",fontsize=14,color=INK)
        ax=fig.add_axes((left,.117,.426,.272))
        show_board(ax, rows,cover,38,14,is_sharp)
        fig.text(left,.065,subtitle,fontsize=10.5,color=MUTED)
    fig.savefig(Path(__file__).with_name("gilbreath-staircases.png"),dpi=165,facecolor=PAPER)
    plt.close(fig)


if __name__ == "__main__":
    main()
