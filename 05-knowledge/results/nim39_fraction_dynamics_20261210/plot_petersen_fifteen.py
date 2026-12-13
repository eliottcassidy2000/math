"""Draw the marked 15-cycle, fifth power and physical mod-two response on identical states."""
from itertools import product
from math import cos, pi, sin
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap, to_rgb
from matplotlib.patches import FancyArrowPatch, Rectangle


LETTERS = 'ABCDE'
COLORS = ('#14675b', '#285d95', '#99531c', '#784679', '#596427')
INK, MUTED = '#1d2a37', '#485562'
STATES = list(product(range(5), range(3)))
SEED_PAIRINGS = (((1, 2), (3, 4)), ((1, 3), (2, 4)), ((1, 4), (2, 3)))


def label(state):
    a, j = state
    return f'{LETTERS[a]}{j}'


def step(state, ticks):
    a, j = state
    return (a + ticks) % 5, (j + ticks) % 3


def physical_response():
    edges = []
    for a, j in STATES:
        pairs = [frozenset((v + a) % 5 for v in pair) for pair in SEED_PAIRINGS[j]]
        edges.append(frozenset(pairs))
    assert len(set(edges)) == 15
    line = np.array([[int(x != y and bool(x & y)) for y in edges] for x in edges])
    two_walks = line @ line
    expected = np.array([[int(a != b) for b, _ in STATES] for a, _ in STATES])
    assert np.all(line.sum(axis=1) == 4)
    assert np.array_equal(two_walks, 4 * np.eye(15, dtype=int) + expected)
    assert len({step((0, 0), t) for t in range(15)}) == len(STATES)
    return two_walks % 2


def styled_axis(fig, rect):
    ax = fig.add_axes(rect)
    ax.set_aspect('equal', adjustable='box')
    ax.set_axis_off()
    return ax


def directed_nodes(ax, coords, ticks, size):
    for state, point in coords.items():
        arrow = FancyArrowPatch(point, coords[step(state, ticks)],
                                arrowstyle='-|>', mutation_scale=11,
                                shrinkA=11.2, shrinkB=11.2,
                                color='#66737c', linewidth=1, zorder=1)
        ax.add_patch(arrow)
    for state, (x, y) in coords.items():
        color = COLORS[state[0]]
        fill = np.array(to_rgb(color)) * .12 + .88
        ax.scatter(x, y, s=size, facecolor=fill, edgecolor=color, lw=1.15, zorder=2)
        ax.text(x, y, label(state), ha='center', va='center', fontsize=8.6,
                color=color, fontweight='bold', zorder=3)


def matrix(ax, response):
    ax.imshow(response, cmap=ListedColormap(['#f5f5ef', '#2b454e']), vmin=0, vmax=1)
    ax.set_aspect('equal')
    ax.set_xlim(-1.18, 14.5)
    ax.set_ylim(14.5, -1.18)
    ax.set_axis_off()
    for n, state in enumerate(STATES):
        for m, target in enumerate(STATES):
            value = response[n, m]
            ax.text(m, n, str(value), ha='center', va='center', fontsize=7.2,
                    color='#d6e2e2' if value else '#535b5a')
        ax.text(n, -.88, label(state), ha='center', va='center',
                fontsize=6.6, fontweight='bold', color=COLORS[state[0]])
        ax.text(-.88, n, label(state), ha='center', va='center',
                fontsize=6.6, fontweight='bold', color=COLORS[state[0]])
    for edge in np.arange(-.5, 15, 1):
        is_boundary = int(edge + .5) % 3 == 0
        for start, end in [((edge, -.5), (edge, 14.5)), ((-.5, edge), (14.5, edge))]:
            ax.plot([start[0], end[0]], [start[1], end[1]],
                    lw=1.15 if is_boundary else .29,
                    color='white' if is_boundary else '#acb7b5', zorder=4)
    ax.add_patch(Rectangle((-.5, -.5), 15, 15, fill=False, edgecolor='#57646a',
                           linewidth=.7, clip_on=False, zorder=5))


def main():
    response = physical_response()
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'mathtext.fontset': 'dejavusans',
                         'text.color': INK, 'font.size': 10})
    fig = plt.figure(figsize=(14, 6.0), facecolor='#ffffff')

    def text_at(x, y, value, **kw):
        return fig.text(x, y, value, ha='left', va='top', **kw)

    text_at(.028, .955, 'Fifteen Petersen edges', fontsize=21, fontweight='bold')
    text_at(.028, .888, 'Each state pairs the four letters left after omitting A, B, C, D or E. '
            'The digit names one of its three pairings.', fontsize=11, color=MUTED)
    columns = (.028, .357, .653)
    for x, title, description in zip(
            columns,
            ('Marked step', 'Five marked steps', 'Two physical steps'),
            (r'$h(a,j)=(a+1,j+1)$', r'$h^5(a,j)=(a,j+2)$', r'$L^2$ over $\mathbb{F}_2$')):
        text_at(x, .782, title, fontsize=14.2, fontweight='bold')
        text_at(x, .73, description, fontsize=10.6, color=MUTED)
    cycle = styled_axis(fig, [.026, .190, .297, .475])
    cycle.set(xlim=(-1.15, 1.15), ylim=(-1.15, 1.15))
    coords = {step((0, 0), t): (cos(pi / 2 - 2 * pi * t / 15), sin(pi / 2 - 2 * pi * t / 15))
              for t in range(15)}
    directed_nodes(cycle, coords, 1, 299)
    cycle.text(0, 0, 'one 15-cycle', ha='center', va='center', color=MUTED, fontsize=10)

    triangles = styled_axis(fig, [.348, .173, .256, .52])
    triangles.set(xlim=(-1.35, 1.35), ylim=(-1.72, 1.72))
    groups = [(-.63, 1.07), (.63, 1.07), (-.63, -.04), (.63, -.04), (0., -1.15)]
    coords = {(a, j): (cx + .43 * cos(pi / 2 - 2 * pi * j / 3),
                       cy + .43 * sin(pi / 2 - 2 * pi * j / 3))
              for a, (cx, cy) in enumerate(groups) for j in range(3)}
    directed_nodes(triangles, coords, 5, 270)
    mat = fig.add_axes([.645, .177, .322, .513])
    matrix(mat, response)

    for x, caption in zip(columns, (
            'One step advances both the omitted letter\nand the pairing index.',
            'Each triangle keeps its omitted letter.\nIts indices follow 0 → 2 → 1 → 0.',
            'In L, neighbors share a pair of letters.\nTwo steps give odd parity exactly across fibers.')):
        text_at(x, .141, caption, fontsize=9.4, color=INK, linespacing=1.5)
    text_at(.028, .040, 'Pairings at A are A0 = BC|DE,  A1 = BD|CE,  A2 = BE|CD.  '
            'Shift every letter cyclically to obtain the other four fibers.',
            fontsize=8.8, color=MUTED)
    fig.savefig(Path(__file__).with_name('petersen-fifteen.png'), dpi=190, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    main()
