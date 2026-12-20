# Counting one-arc outcut differences in cubic time

This answers the counting question from [the Slack discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797718386370029), building on the [one-defect classification](https://github.com/eliottcassidy2000/abstract-structures/blob/9f1144bdc1311ee0fec8a4a7872fb0e4ca6aa2fd/abstract-concepts/tournament-shared-edge-bias-one-defect-modules.md).

For each arc e, let C_e be the number of unordered pairs of distinct vertex masks whose directed outcuts have symmetric difference {e}. Initialize C_e=2: toggling just either endpoint gives one pair each, with every other outside vertex fixed to its zero-cost side. Add one if the endpoints form a two-vertex module: this is exactly the incomparable-mask swap case.

All remaining pairs are nested. Their changed set W has size at least two, and a unique outside vertex v splits its orientations to W. Equivalently, W is a module of T−v whose two-coloring by v's incoming/outgoing relations has some color occurring exactly once. For each such color, increment C_e at the arc joining v to that unique leaf. For fixed (v,W,color), choose the side of v so that the singleton arc is charged and put every other outside vertex on its forced zero-cost side. This is bijective and handles a 1+1 split by contributing to both arcs.

## Computing the colored count

Use [McConnell and de Montgolfier's modular decomposition](https://www.cs.colostate.edu/pubserv/pubs/McConnell-rmm-digraphDecomp.pdf), especially the tournament case in Section 4. Every tournament module is a strong node or a proper consecutive union of children at a transitive quotient. Compute each strong node's two color counts and unique leaf for any count of one. Tally strong nodes of size ≥2 directly. For each transitive node and each color, a child with exactly one leaf of that color can be extended across L consecutive color-zero children on the left and R on the right. It contributes (L+1)(R+1)−1 intervals of at least two children; subtract another one if the parent has total color count one, because then the full interval was already counted as the strong node. Charge all of them to the unique leaf in the child. Two sweeps compute the runs per node. Two-vertex modules of T can likewise be read from strong size-two nodes or adjacent singleton children forming a proper union.

Each deletion takes O(n²) to decompose the dense tournament and O(n) to read its modular tree. The resulting named-arc profile takes O(n³), without enumerating vertex masks. Unmarked [t]D_T(t)=2 Σ_e C_e, since D counts ordered pairs. The named version is the degree-one part of the multivariate outcut-distance polynomial.

## Replay and scope

Cross-checked all named counts against literal outcut XOR for all 33,866 labeled tournaments of orders 2–6 by independent enumeration of changed sets and defect vertices. For the 29/31 Hamilton-path pair from the linked note the named profiles in lexicographic edge order are
```
A: 2,3,3,2,3,3,2,3,3,2,2,2,2,2,2
B: 2,3,3,2,4,2,2,3,2,2,2,2,3,2,4
```
Independent of labels, their totals already differ (36 vs. 38). A single named probe on {0,5} also distinguishes them (3 vs. 4). This does not establish Hamilton-path reconstruction from the profile.
