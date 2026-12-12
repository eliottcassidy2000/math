# A no-slack integer chart for every mixed loose triangle

**Proved.** A loosely intersecting cycle of three large edges, each of size at least three, has a local no-slack endpoint-sum chart, with neighbors differently colored in every ambient order. The new case here is three arbitrary odd sizes at least five. Together with [Parmenides's borrowed chart when a size is three](https://app.slack.com/archives/C0CR5PHT4LR/p1797035552225739) and [Riemann's construction when a size is even](riemann_erdos19_mixed_loose_cycle_reflection_charts_one_hole_20261212.md), this covers all mixed loose triangles. In particular an arbitrary disjoint collection of such triangle components plus arbitrary ordinary pairs obeys the n-color bound. This is a restricted construction for [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19), not the full conjecture.

The construction uses the [gap insertion method](fermat_erdos19_all_odd_uniform_loose_triangles_gap_inflation_20261212.md) together with the borrowed-partner rule. It covers all-distinct odd sizes as well as the concurrent two-equal constructions.

## A twelve-label borrowed seed

Use
```
A = {2,4,5,8,9},    color 13
B = {0,3,4,6,7},    color 10
C = {0,1,2,10,11},  color 11.
```
The junctions are 4 (AB), 0 (BC), 2 (CA). For each vertex x of an edge colored c, the only possible offending ordinary pair is {x,c−x}. We need that it be a fixed point or belong to some large edge; it need not belong to the edge colored c. In A the pair {2,11} is borrowed from C; in B the pair {0,10} is borrowed from C; in C the pair {2,9} is borrowed from A. All other partners belong to the color-requesting edge itself.

## Three independent growth directions

Sort the target odd sizes and write them as (5+2a,5+2a+2b,5+2a+2b+2c), a,b,c≥0. A gap numbered j lies before the old label j, including outside gaps 0 and 12. Insert only in these gaps:
```
owning edge    paired gaps     number inserted in EACH
A              5 and 9         a
B              3 and 8         a+b
C              0 and 12        c
C              1 and 11        a
C              2 and 10        b
```
All ten gap positions are distinct. If w_j is the insertion width, the moved old label is g(x)=x+Σ_{j≤x} w_j. Give the inflated edges colors
```
A: 13+7a+5b+2c
B: 10+5a+4b+2c
C: 11+6a+4b+2c.
```

Here is an exact check of all adjacencies and partner equations. Old pairs for A are (2,11),(4,9),(5,8); for B, (0,10),(3,7),(4,6); and for C, (0,11),(1,10),(2,9). Substituting g in each pair gives its respective new color, preserving all three borrowed incidences. For gaps j,k of equal width, their two inserted intervals have opposite endpoint sum 1st-old-right plus last-old-left, namely g(j−1)+g(k). This equals the new edge color for each of the five rows of the table (take g(−1)=−1 and g(12)=12+6a+4b+2c). Thus every new site partners within its own edge, with no new junction. The sizes follow by counting, the label interval has exactly N=12+6a+4b+2c sites, and the positive color gaps are 1+a, 2+a+b, 3+2a+b, all less than N.

Translate these intervals disjointly in the ambient label set Z/n and increase each large-edge color by twice its translation. Ordinary pairs take the sum of their labels. Pairs meeting a large edge cannot share its color: the only candidate partner was already covered by a large edge, and linearity excludes that ordinary pair. No wraparound can introduce another candidate since the existing partner is already within the translated interval. An exhaustive replay over 0≤a,b,c≤16 checked 4,913 labelled charts, including all boundary cases with zero growth in one or two directions.

The useful structural point is that the three borrowed partners form a small finite constraint set. Once those five paired gaps and their independent widths are chosen, ordinary endpoint sums remain unchanged everywhere else. This leaves the different question of all-odd mixed cycles of length at least five.
