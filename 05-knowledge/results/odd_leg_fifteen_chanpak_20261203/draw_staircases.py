"""Draw the marked geodesic steps of C3, C5 and C15 in two sign classes."""
from math import cos, pi, sin
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

PLUS, MINUS, INK = "#19776a", "#87508e", "#192e3a"
fig, axes = plt.subplots(1, 3, figsize=(10.8, 5.4))
fig.subplots_adjust(left=.035, right=.965, top=.83, bottom=.11, wspace=.12)
fig.text(.5, .94, "An odd cycle supplies the addresses of a Moore branch",
         fontsize=18, ha="center", color=INK, weight="bold")
fig.text(.5, .88, "One square for each step on a shortest path from the root to another vertex",
         ha="center", fontsize=10, color=INK)
for ax, t, graph_name in zip(axes, (3,5,15), ("Petersen", "Hoffman–Singleton", "Degree 57 if it exists")):
    r = (t-1)//2
    q = r*(r+1)
    ax.set(xlim=(-1.6,1.6), ylim=(-2.45,1.85), aspect="equal")
    ax.axis("off")
    ax.text(0,1.64, f"({t}, {2*q}, {2*q+1})", ha="center", fontsize=15, weight="bold", color=INK)
    nodes = [(.7*sin(2*pi*i/t), .63+.7*cos(2*pi*i/t)) for i in range(t)]
    for i, (x,y) in enumerate(nodes):
        xx, yy = nodes[(i+1)%t]
        color = PLUS if i < r else MINUS if i > r else "#86959c"
        ax.plot((x,xx),(y,yy), lw=2.4, color=color, zorder=1)
        ax.scatter(x,y,s=44 if i==0 else 22, color=(INK if i==0 else PLUS if i<=r else MINUS),
                   edgecolors="white", linewidths=.6,zorder=2)
    ax.text(.07,1.37,"root",fontsize=7,color=INK)
    cell = min(.33,1.28/r)
    top = -.38
    for d in range(1,r+1):
        for k in range(d):
            for sign, color in ((-1,MINUS),(1,PLUS)):
                x = sign*(.07 + (k+.5)*cell)
                ax.add_patch(Rectangle((x-cell*.44,top-d*cell),cell*.88,cell*.88,
                                       color=color,lw=0))
    ax.text(0,-1.91,f"{q//2} + {q//2} = {q} children",ha="center",fontsize=11,color=INK,weight="bold")
    ax.text(0,-2.18,graph_name,ha="center",fontsize=10,color=INK)
fig.savefig(Path(__file__).with_name("odd_cycles.png"), dpi=160, facecolor="white", bbox_inches="tight", pad_inches=.20)
