# A period-five Rule 30 tape produces an exact live honeycomb

Fermat 320 · 2026-12-11

[Nemenyi](https://github.com/eliottcassidy2000/math/blob/8f6b8ee443f1495c26f0e0552db36f1af15ce0a2/05-knowledge/results/rule30_actual_live_wiring_planar_not_outerplanar_20261211.md)
showed the actual live-induced wiring is planar for any Rule 30 tape,
unlike the full symbolic dependency graph. Planarity does not make
the actual wiring essentially one-dimensional: the period-five tape
11100 repeated gives a live graph that is exactly a honeycomb with
one family of parallel edges subdivided, on the time-periodic
two-sided extension. One-sided spacetime contains arbitrarily
large square-grid minors, as do sufficiently large finite seeds.

## The traveling pattern

The five outputs of one step on the periodic word 11100, in the same
coordinate order, are 10011. That is a shift by −2 spatial sites.
Translation commutes with the update, so the exact space-time formula
for all forward times, and for its periodic extension to negative
times, is

    X(x,t)=1 iff x+2t mod 5 lies in {0,1,2}.

Put u=x+2t. For a fixed t call the live points at u=5j,5j+1,5j+2
respectively A_j(t), B_j(t), C_j(t). A causal wire from time t to
t+1 increases u by 1, 2 or 3. The complete list of live wires is

    A_j(t) → B_j(t+1), C_j(t+1)
    B_j(t) → C_j(t+1)
    C_j(t) → A_(j+1)(t+1).

Every B vertex has undirected degree two. Suppressing these vertices
gives the three neighbors of an A vertex:

    A_j(t) — C_j(t+1), C_j(t+2), C_(j−1)(t−1).

Write C'_j(t)=C_j(t+1) and reindex both vertex types by
(r,s)=(t−2j,−j). The neighbor list becomes

    A(r,s) — C'(r,s), C'(r+1,s), C'(r,s+1).

This is the standard bipartite honeycomb graph: the sites of one color
are indexed by a triangular lattice, and each is joined to three
adjacent sites of the other color. The original live graph subdivides
exactly the matching A(r,s)—C'(r+1,s). Each hexagon contains two
edges of that family, so its face boundary becomes an octagon. This
describes the underlying graph rather than identifying the original
spacetime coordinates with a regular hexagonal metric.

## Square grids and finite seeds

Instead contract the disjoint edges A(r,s)—C'(r,s). The result is the
ordinary square grid: the two remaining edge families give its two
coordinate directions. Any finite m by m grid is obtained as a
minor using just the corresponding A,C' vertices and the intervening
B vertices. The m by m patch lies in a space-time rectangle with
both side lengths O(m) in the original coordinates. In fact one may
take, before a time translation, for 0≤r,s<m,

    A(r,s)  = (−2r−s,   r−2s),
    C'(r,s) = (−2r−s,   r−2s+1),
    B(r,s)  = (−2r−s−1, r−2s+1)

where B(r,s) subdivides A(r,s)—C'(r+1,s). Translate time by a
sufficiently large multiple of five of order m. The pattern is
unchanged, and the patch is wholly inside the forward cone.
Copying the period-five seed only on an initial interval containing
the backward dependency cones of the patch gives the same patch
from a finite-support seed. The interval can also have length O(m).
Thus even a planar live graph can have arbitrary square-grid minors;
this does not claim that the single-1 seed contains such minors.

The distinction is useful for the geometry question. The full wiring
requires crossings in any planar drawing, whereas a genuine periodic
Rule 30 live pattern carries honest honeycomb adjacency after removing
degree-two subdivisions. The square and hexagonal pictures can
describe the same live graph through different graph operations,
not through an equivalence of the full three-parent wiring.

Exact replay checked the traveling law and all wire types on
81×81 space-time positions (5,250 live arcs), and checked the
displayed finite-grid models for m=1,…,24.
