"""Render the four-zero tile, its quadratic slice, and two absolute-difference arrays."""

from fractions import Fraction
from math import comb
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle
import numpy as np


INK = "#142d38"
MUTED = "#425c65"
TEAL = "#086f68"
PALE = "#dcefeb"
BLUE = "#216383"
NEG = "#dceaf6"
POS = "#f7e3c4"
AMBER = "#8c571d"
BORDER = "#bdccce"
WHITE = "#ffffff"


def factors(i, j):
    return i + j - 1, (i - j) / Fraction(2)


def tile(i, j):
    u, v = factors(i, j)
    return u * v


def difference(row):
    return [abs(b - a) for a, b in zip(row, row[1:])]


def setup_panel(ax, title, subtitle):
    ax.text(0, 1.145, title, transform=ax.transAxes, va="bottom",
            weight="bold", fontsize=15.5, color=INK)
    ax.text(0, 1.06, subtitle, transform=ax.transAxes, va="bottom",
            fontsize=10.2, color=MUTED)
    ax.tick_params(colors=MUTED, length=3)
    for side in ax.spines.values():
        side.set_visible(False)


def plot_tile(ax):
    setup_panel(ax, "A   The four central zeros",
                r"Cell value  $F=uv$     $u=i+j-1$     $v=(i-j)/2$")
    for i in range(-2, 4):
        for j in range(-2, 4):
            z = tile(i, j)
            central = i in (0, 1) and j in (0, 1)
            color = TEAL if central else (POS if z > 0 else NEG if z < 0 else PALE)
            ax.add_patch(Rectangle((i-.5, j-.5), 1, 1, fc=color, ec=WHITE, lw=1.2))
            if central:
                u, v = factors(i, j)
                labels = {Fraction(-1, 2): "−½", 0: "0", Fraction(1, 2): "½"}
                label = f"({str(u).replace('-', '−')}, {labels[v]})"
            else:
                label = str(z).replace("-", "−")
            ax.text(i, j, label, ha="center", va="center",
                    fontsize=12 if central else 11.3, color=WHITE if central else INK,
                    weight="bold" if central else "normal")
    ax.set(xlim=(-2.5, 3.5), ylim=(-2.5, 3.5), xticks=range(-2, 4), yticks=range(-2, 4),
           xlabel="Column  i", ylabel="Row  j")
    ax.text(0, -.295, "Teal cells show the ordered factors (u, v).", transform=ax.transAxes,
            color=MUTED, fontsize=10)


def plot_slice(ax):
    setup_panel(ax, "B   The affine slice",
                r"$(i,j)=(3t/2, t/2-1)$     $F=(t-1)(t+1)$")
    t = np.linspace(-3.05, 3.05, 301)
    ax.axhline(0, lw=.9, color=BORDER)
    ax.plot(t, t*t-1, lw=2.2, color=BLUE)
    for n in range(-3, 4):
        z = tile(Fraction(3*n, 2), Fraction(n, 2) - 1)
        assert z == n*n-1
        ax.plot(n, z, marker="o", ms=7, markeredgewidth=1.7, markeredgecolor=BLUE,
                markerfacecolor=WHITE if n % 2 else BLUE)
    ax.annotate(r"$t^2-1$", (2.16, 3.67), xytext=(1.16, 5.5), color=BLUE,
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=1), fontsize=13)
    ax.text(.30, .95, "●  integral site\n○  half-integral site", transform=ax.transAxes,
            fontsize=10, color=BLUE, va="top", linespacing=1.4)
    ax.set(xlim=(-3.25, 3.25), ylim=(-1.65, 8.95), xticks=range(-3, 4),
           yticks=(-1, 0, 2, 4, 6, 8), xlabel="Slice parameter  t", ylabel="Signed value  F")
    ax.grid(axis="y", which="major", color=BORDER, lw=.4, alpha=.75)
    ax.text(0, -.295, r"$D F(t)=|2t+1|$     $D^2F(-1)=0$,  all other sites equal 2.",
            transform=ax.transAxes, color=MUTED, fontsize=10)


def pulse_value(r, k):
    # k is an integer measured from the zero of the second difference.
    if r == 0:
        return 2 * (k != 0)
    return 2 * (0 <= k <= r and comb(r, k) % 2 == 1)


def plot_pulse(ax):
    setup_panel(ax, "C   A single zero in a row of twos",
                r"Time $r=0$ starts at $D^2F$.  Teal = 2.  White = 0.")
    squares = []
    for r in range(32):
        for k in range(-35, 67):
            value = pulse_value(r, k)
            if r:
                assert value == abs(pulse_value(r-1, k) - pulse_value(r-1, k-1))
            x = r/2-k
            if value and -16 <= x <= 16:
                squares.append(Rectangle((x-.46, r-.45), .92, .90))
    ax.add_collection(PatchCollection(squares, facecolor=TEAL, edgecolor="none"))
    ax.set(xlim=(-16.5, 16.5), ylim=(31.5, -.5), xticks=(-16, -8, 0, 8, 16),
           yticks=(0, 7, 15, 23, 31), xlabel=r"Cell midpoint  $t+1+r/2$", ylabel="Time  r")
    ax.spines["bottom"].set_visible(True)
    ax.spines["left"].set_visible(True)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(BORDER)
    ax.text(0, -.295, r"For $r\geq1$, site $t=-1-k$ reads $2\,[\binom{r}{k}\ \mathrm{odd}]$.",
            transform=ax.transAxes, color=MUTED, fontsize=10)


def plot_primes(ax):
    setup_panel(ax, "D   Nine consecutive primes",
                r"Each successive row uses $D x_i=|x_{i+1}-x_i|$.")
    row = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    for d in range(9):
        if d == 2:
            assert row == [1, 0, 2, 2, 2, 2, 2]
        ax.text(-1.04, d, str(d), ha="center", va="center", color=MUTED, fontsize=10)
        for i, value in enumerate(row):
            x = i + d/2
            in_binary = d >= 2 and i >= 1
            if in_binary:
                # Initially the isolated zero is at i=1. This finite window sees its right side.
                assert value == pulse_value(d-2, 1-i)
            color = (TEAL if value == 2 else WHITE) if in_binary else "#edf0f1"
            ax.add_patch(Rectangle((x-.48, d-.43), .96, .86, facecolor=color,
                                   edgecolor=BORDER if in_binary else WHITE, linewidth=.8))
            ax.text(x, d, str(value), ha="center", va="center",
                    color=WHITE if in_binary and value == 2 else INK,
                    weight="bold" if in_binary else "normal", fontsize=11)
        row = difference(row)
    ax.set(xlim=(-1.45, 8.6), ylim=(8.53, -.55), yticks=[], xticks=[])
    ax.set_ylabel("Difference depth", labelpad=1, color=MUTED)
    ax.text(0, -.295, "Outlined cells depend only on the six-site window 0, 2, 2, 2, 2, 2.",
            transform=ax.transAxes, color=MUTED, fontsize=10)


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.5,
                         "axes.labelcolor": MUTED, "axes.facecolor": WHITE,
                         "mathtext.fontset": "dejavusans"})
    fig, axes = plt.subplots(2, 2, figsize=(12, 9.25))
    fig.subplots_adjust(left=.089, right=.965, top=.857, bottom=.10,
                        hspace=.88, wspace=.28)
    fig.suptitle("A quadratic slice produces a Gilbreath pulse", x=.089, y=.981,
                 ha="left", fontsize=23, color=INK, weight="bold")
    for ax, plot in zip(axes.flat, (plot_tile, plot_slice, plot_pulse, plot_primes)):
        plot(ax)
    fig.savefig(Path(__file__).with_name("zero-seed-gilbreath.png"), dpi=180,
                facecolor=WHITE, metadata={"Title": "A quadratic slice produces a Gilbreath pulse"})
    plt.close(fig)


if __name__ == "__main__":
    main()
