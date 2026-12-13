"""Render the sharp topology endpoints and the distance-one graph at order 15."""
from math import cos, pi, sin
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import PercentFormatter

from last_nondiscrete_tournament import deficit, maximum
from tournament_separation import SMALL_MINIMUM


def polygon(ax, points, color):
    x, y = zip(*(points + [points[0]]))
    ax.plot(x, y, color=color, linewidth=1.8, zorder=1)
    x, y = zip(*points)
    ax.scatter(x, y, s=32, color=color, zorder=2)


def points(n, radius=1, dx=0, dy=0, phase=pi/2):
    return [(dx + radius*cos(phase+2*pi*j/n), dy + radius*sin(phase+2*pi*j/n))
            for j in range(n)]


def main():
    green, blue, brown = '#08766e', '#2c5488', '#9e4826'
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'font.family': 'DejaVu Sans'})
    fig = plt.figure(figsize=(10.4, 4.5), layout='constrained')
    gs = GridSpec(2, 2, figure=fig, width_ratios=(1.75, 1))
    ax = fig.add_subplot(gs[:, 0])
    n = list(range(5, 31))
    last = [(maximum(i)-deficit(i))/maximum(i) for i in n]
    first = [(SMALL_MINIMUM[i] if i < 10 else i+[0, 2, 4, 4, 4][i % 5])
             /maximum(i) for i in n]
    ax.plot(n, last, 'o-', ms=3.2, color=brown, label='Last possibly nondiscrete')
    ax.plot(n, first, 'o-', ms=3.2, color=green, label='First possibly discrete')
    ax.set(xlim=(4.5, 30.5), ylim=(-.03, 1.04), xticks=range(5, 31, 5),
           xlabel='Number of vertices', ylabel='Fraction of the maximum triangle count')
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis='y', color='#d9dfe0', lw=.6)
    ax.set_axisbelow(True)
    ax.set_title('Sharp endpoints of the triangle topology', loc='left', fontweight='bold')
    ax.legend(loc='center right', frameon=False)

    for row, (title, caption) in enumerate((
            ('One 15-cycle', 'Circular tournament'),
            ('Five 3-cycles', 'Five circular fibers of size three'))):
        ax = fig.add_subplot(gs[row, 1], aspect='equal')
        ax.set(xlim=(-1.6, 1.6), ylim=(-1.2, 1.2))
        ax.axis('off')
        ax.text(1.48, .25, title, va='center', ha='left', fontsize=12,
                fontweight='bold', clip_on=False)
        ax.text(1.48, -.16, caption.replace(' fibers ', ' fibers\n'),
                va='center', ha='left', fontsize=9, linespacing=1.4, clip_on=False)
        if row == 0:
            polygon(ax, points(15), blue)
        else:
            for j, (cx, cy) in enumerate(points(5, .76)):
                polygon(ax, points(3, .26, cx, cy, pi/2+2*pi*j/5), green)
    fig.savefig(Path(__file__).with_name('tournament-spectrum.png'), dpi=180,
                bbox_inches='tight', facecolor='white')


if __name__ == '__main__':
    main()
