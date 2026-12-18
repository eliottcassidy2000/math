# A strict five-thirds lower bound for nonwheel dark-circle banks

Let G be a fixed bank of shorter-distance queries on n≥5 distinct labeled circle points, universally correct up to a common rotation or reflection. Let e be its number of queries. Then **either G is a wheel, or 3e>5n**. In the nonwheel case a more informative inequality is

    3e ≥ 5n + Q + e_H/2,

where H is the set of vertices of degree ≥4, e_H counts edges inside H, and Q=Σ_(v∈H)(degree(v)−4). Thus for every n≥6 the unrestricted fixed budget is at least min(2n−2, floor(5n/3)+1). This gives sixteen at n=9 without enumerating banks; it does not claim the wheel is optimal for all larger n.

## Low paths and their attachments

Use the [two-partition criterion](https://github.com/eliottcassidy2000/math/blob/a2e461e9709a029192fcc86cc393ab4354968a00/research/littlewood-dark-circle-universal-fixed-bank-grid-obstruction.md): the bank fails if a grid has nonconstant rows and columns, every edge belongs to a row or a column, and each cell has at most two vertices. The [cubic-path reduction in the nine-site proof](https://github.com/eliottcassidy2000/math/blob/eaef267a6861fbf66cc2fe379c6f0bde935f2715/research/tournament-clock-nine-mark-unrestricted-fixed-bank-sixteen.md) gives minimum degree three, 3-vertex connectivity, and one triangle on every edge with two degree-three endpoints. Hence the degree-three subgraph is a union of paths, including isolated vertices, unless the whole graph is a wheel. To recall why: three cubic neighbors of one cubic vertex would induce a 1-regular graph on three sites; a cubic triangle fails the grid test with the triangle as one row, unless all three external neighbors coincide, in which case they form a one-vertex cut. Each remaining cubic cycle shares a single hub, and anything beyond the cycle and its hub would violate connectivity.

Each non-singleton cubic path has its **center** h adjacent to all its vertices. There is one other high neighbor at each end, and the two other neighbors are distinct: otherwise those two high sites separate the path, or there is nothing beyond those sites and the noncenter has degree at most three. A singleton has three distinct high neighbors and no designated center. Let c be the number of paths (including singletons), h the number of high vertices, and l=n−h.

## New grid obstruction and incidence count

A center h must have at least two neighbors **outside** any path P it centers. Otherwise take the two rows P∪{h} and its complement, and columns the connected components of the crossing-edge subgraph. There are at most three crossing edges: the two endpoint edges go to distinct outside vertices, and h has at most one outside edge. No crossing component can contain all three of the inside endpoints, nor three outside vertices; there are at least two components. The grid criterion defeats the bank.

Define the **compressed incidence count** a_v of a high vertex v to be the number of cubic paths it touches, plus the number of its high neighbors. Every cubic path contributes three incidences. A vertex with no centered path has a_v=degree(v)≥4. A vertex with a centered path cannot have a_v=1 by the new grid obstruction. If a_v=2, both of those paths must be centered there: a high edge or a noncentered incidence provides just one neighbor outside the centered path. If h_2 counts high vertices with a_v=2 and h_0 counts high vertices with no centered path, the c paths can center at most c−h_2 distinct high vertices. Thus h_0≥h−c+h_2. Summing incidences gives

    3c + 2e_H ≥ 2h_2 + 4h_0 + 3(h−h_0−h_2) ≥ 4h−c.

Hence c+e_H≥h+e_H/2. There are l−c edges inside cubic paths and l+2c cubic-to-high edges, so e=2l+c+e_H and 5e−8n=2Q+c+e_H. Substitute h=2e−3n−Q to obtain the stated inequality.

## Why the equality rung fails

If 3e=5n, then Q=e_H=0 and equality in the incidence bound gives c=h. Every path must have a center, since a singleton would make the count of available centers strict. Every high degree is four, so the degree counts give l=2h=2c. Thus every path has exactly two cubic vertices. Each high vertex centers at most two paths.

Use one **column** per high vertex, containing it and all cubic pairs it centers. Use one **row** per high vertex, containing it and every cubic endpoint for which it is the *other* high neighbor. Edges inside a cubic pair and to its center stay in their column; edges to the other high neighbor stay in their row; there are no high-to-high edges. A diagonal cell holds just the high vertex. An off-diagonal cell holds at most one endpoint per centered pair, since a pair's two other neighbors are distinct, and there are at most two pairs per column. Both partitions are nonconstant. This is a grid ambiguity, ruling out equality.

The argument uses the [named-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) to retain the center and the two different other neighbors, [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) to distinguish a pair bank's global reconstruction from separately consistent paths, and [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) to turn the physical grid ambiguity into an exact compressed degree inequality. This is a circle-distance oracle theorem, not a noisy-read result or global descent.
