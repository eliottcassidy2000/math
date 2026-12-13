"""Draw the prime winner paths and the forced union from computed values."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Polygon, Rectangle
import numpy as np

from gilbreath_disjoint_staircases import chain, witnesses
from gilbreath_nested_staircases import odd_primes, triangle

ink = "#162e42"
muted = "#476276"
orange = "#fa9740"
teal = "#008779"
purple = "#704099"
red = "#b62634"
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.titleweight": "bold",
                     "text.color": ink, "axes.labelcolor": muted,
                     "xtick.color": muted, "ytick.color": muted,
                     "axes.edgecolor": "#d7e1e8", "axes.spines.top": False,
                     "axes.spines.right": False})
q = odd_primes(1100)
g = [(b-a)//2 for a, b in zip(q, q[1:])]
a = list(triangle(g))
bases = chain(witnesses(g, 2), 85, 171)
assert len(bases) == 14
fig, (left, right) = plt.subplots(1, 2, figsize=(13.2, 5.75))
fig.subplots_adjust(left=.058, right=.975, top=.76, bottom=.19, wspace=.22)
fig.text(.045, .925, "One prime gap wins twice. A single disjoint layer reaches the boundary.",
         fontsize=17.3, weight="bold")
fig.text(.045, .862, "Each square shows a half-gap or an absolute difference. Orange starts at 2, equivalent to 4 in the original triangle.",
         fontsize=11.2, color=muted)
left.set_title("A   Two contacts from 113 to 127", loc="left", fontsize=12.5, pad=12)
data = np.array([row[19:34] for row in a[:10]])
left.imshow(np.minimum(data, 3), extent=(18.5, 33.5, 9.5, -.5), vmin=0, vmax=3,
            cmap=ListedColormap(["#edf2f5", "#cbdbe5", "#ffca8d", orange]),
            interpolation="none", aspect="auto")
for x in range(19, 34):
    left.axvline(x-.5, color="white", lw=1.5)
for t in range(10):
    left.axhline(t-.5, color="white", lw=1.5)
    for x in range(19, 34):
        left.text(x,t,str(a[t][x]),fontsize=9.7, ha="center", va="center",
                  weight="bold" if a[t][x]>1 else "regular", zorder=7)
left.plot([18.5, 28.5], [18.5/3, 9.5], color=red, lw=1.55, ls="--")
for moves, start, hue in [("LLLL", 0, ink), ("LLLLLLL", 4, teal), ("LLLLRRRR", 4, purple)]:
    xx = [28 - moves[:t].count("L") for t in range(start, len(moves)+1)]
    yy = list(range(start, len(moves)+1))
    left.plot(xx, yy, color=hue, lw=3, zorder=4, marker="o", mfc="#fff9ec",
              mec=hue, mew=1.75, ms=15)
left.set_xticks([19,21,24,26,28,30,33])
left.set_yticks(range(10))
left.set_xlabel("Gap column x")
left.set_ylabel("Depth t")
right.set_title("B   Fourteen bases force one triangle", loc="left", fontsize=12.5, pad=12)
right.set_xlim(77,176)
right.set_ylim(93,-4)
right.set_yticks([0,20,40,60,85])
right.set_xticks([85,110,135,155,170])
right.set_xlabel("Gap column x")
right.set_ylabel("Depth t")
right.grid(axis="y",lw=.5,color="#dbe4ed",zorder=-1)
right.add_patch(Polygon([(85,0),(170,0),(85,85)],facecolor="#e0f0f0", edgecolor=teal,
                        lw=1.6, zorder=2))
right.plot([77,93],[77,93],color=red,lw=2,ls="--",zorder=3)
right.plot([85],[85],"o",ms=8,color=red,zorder=5)
right.annotate("Forced apex (85, 85)\nmeets the outer line x = t",
               (85,85), (102,79), fontsize=10.5, color=red, va="center",
               arrowprops=dict(arrowstyle="-",lw=1.2,color=red))
for i, (l,r) in enumerate(bases):
    w = r-l
    for t in range(w):
        right.add_patch(Rectangle((l-.5,t-.5),w-t,1,facecolor=orange if i%2 else "#ffbb74",
                                  edgecolor="none",zorder=4))
    right.plot(l,w-1,"o",color=ink,ms=3,zorder=5)
right.text(91,26,"Every joined pair shares\na top-row column.",color=ink,fontsize=11,zorder=6)
right.text(128,58,"The triangle must cover\neven the unmarked cells.",fontsize=10.6,
           color=teal,weight="bold",zorder=6)
fig.text(.058,.052,"Both paths reach x = 3t. Each pays 2, 1, 1, 1 after removing zeros.",color=muted,fontsize=10.1)
fig.text(.57,.052,"The collision concerns the cover. The orange cells stay clear.",color=muted,fontsize=10.1)
fig.savefig(Path(__file__).with_name("gilbreath-prime-seams.png"), dpi=154)
