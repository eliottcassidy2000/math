"""Render the eight annihilator directions of F_7^2 at parameter eleven."""
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


def annihilator(s, t):
    if t:
        return str(-s * pow(t, -1, 7) % 7)
    return "∞" if s else "all 8"


def main():
    # Labels distinguish all directions without reliance on color perception.
    colors = ["#b6dcd2", "#f8cfad", "#cbd9f2", "#eed5df",
              "#d9d3ef", "#dfdfb6", "#fadf9e", "#bcdee8"]
    fills = dict(zip([str(i) for i in range(7)] + ["∞"], colors))
    fills["all 8"] = "#23404b"
    counts = Counter(annihilator(s, t) for s in range(7) for t in range(7))
    assert counts == {key: 1 if key == "all 8" else 6 for key in fills}
    fig, ax = plt.subplots(figsize=(6.1, 6.65), facecolor="white")
    fig.subplots_adjust(top=.83, bottom=.16, left=.15, right=.90)
    fig.text(.50, .946, "Which of the eight septics splits?", ha="center",
             fontsize=19, weight="semibold", color="#15333b")
    fig.text(.50, .897, "Parameter 11   ·   Frobenius multiplier 1", ha="center",
             fontsize=11.8, color="#46636b")
    for s in range(7):
        for t in range(7):
            value = annihilator(s, t)
            ax.add_patch(FancyBboxPatch((s-.46, t-.46), .92, .92,
                         boxstyle="round,pad=0.01,rounding_size=0.09",
                         linewidth=0, facecolor=fills[value]))
            ax.text(s, t, value, ha="center", va="center", fontsize=13,
                    weight="semibold", color="white" if value == "all 8" else "#193840")
    ax.set(xlim=(-.5, 6.5), ylim=(-.5, 6.5), aspect="equal",
           xticks=range(7), yticks=range(7),
           xlabel="First translation coordinate  s", ylabel="Second translation coordinate  t")
    ax.tick_params(length=0, labelcolor="#46636b", pad=5)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.text(.50, .065, "Cell label j solves  s + jt = 0  modulo 7.", ha="center",
             color="#274953", fontsize=11)
    fig.text(.50, .029, "∞ denotes the direction t = 0. At the origin all eight split.", ha="center",
             color="#46636b", fontsize=10)
    fig.savefig(Path(__file__).with_name("directions.png"), dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    main()
