# Fano-cap returns in the literal metagraph and a Moore two-bank obstruction

Follow-up to the [projective odd-cycle cap and deficit-one repair](../projective_odd_cycle_caps_and_deficit_20261208/README.md), [rooted Moore pentagon fillings](../moore_pentagon_fillings_smooth_simplex_20261208/README.md), [Singer pencil](../singer_pencil_mirrors_chanpak_20261208/README.md), and [strong versus split Fermat witnesses](../fermat_f5_path_factorization_20261208/README.md). In each case the point is to preserve **how** local routes connect, not just how many there are.

## The metagraph really does see a lost distinction

In the standard fixed-Hamiltonian-path model, let a move complement all arcs off a chosen Hamiltonian path while retaining the path. Let s,t be its start and end. For each labeled vertex v the exact outdegree rule is

    d_new(v)=n−1−d_old(v)+[v=s]−[v=t].

In the completely reversed tournament the d term is complemented. Restoring a directed path adds one outgoing arc at the start, subtracts one at the end, and makes zero net change internally. A move always leaves a regular tournament irregular. A two-move return to regularity must reuse the **same ordered endpoint pair**. This is a continuation guard carried by a marked path, not by a Hamiltonian count or mere unlabeled adjacency.

Fix the standard Fano plane on the seven labels and orient each line as a directed triangle. Every resulting tournament is regular. In all 128 of these presentations there are exactly **two** Fano caps, but their overlap differs:

| H | Presentations | Caps | Shared lines |
|---:|---:|---:|---:|
| 171 | 112 | 2 | 3 |
| 189 | 16 | 2 | 0 |

So even the **number of caps** forgets what the incidence of the two caps recovers. The replay checks the 30 labeled Fano systems. For the full-color fixed-path readout, using the axis-reflection test on the tiling, weights on these marked moves are:

| Starting H | Blue first moves | Black first moves |
|---:|---:|---:|
| 171 | 3024 | 16128 |
| 189 | 1008 | 2016 |

These count (presentation, actual Hamiltonian path) pairs, not edges of the unlabeled quotient. A one-step exit cannot land on **any** Fano cap, because every Fano cover forces regularity. It also destroys at least three of the originally marked lines: the six path edges hit at least three marked triangles, and a directed triangle persists under the off-path complement precisely when the path uses none of its edges.

Two marked moves can restore or change the cap. For example with starts/ends 0 and 3, use paths

    0,2,5,4,1,6,3    then    0,1,2,5,4,6,3.

The exact counts are 171→151→189; both moves are black. The same labeled original seven Fano lines are cyclic again, but now the companion cap is disjoint rather than sharing three lines. In the complete replay, after excluding the literal undo, there are 2016 such same-original-cap routes from 171 to 189 and 2016 in reverse. Other endpoint-aligned routes land at 175, regular but without a Fano cap (31,248 from 171 and 5,376 from 189). Matching endpoints is necessary for restoring regularity, not sufficient for restoring the incidence object. This is why a useful quotient needs the marked edge pair and a cap-overlap readout, rather than just a count-labeled node.

## Moore: local tables already forced, compatibility still open

Degree two gives all odd cycles when diameter is allowed to vary, but only C₅ at diameter two. [Damerell](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/on-moore-graphs/7493026A705CB99FF75E46AE47FB06AA) rules out diameter at least three for noncycles. The [Hoffman–Singleton degree list](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) at diameter two is 2,3,7,57, with Petersen and Hoffman–Singleton the realized next rungs and degree 57 still open. These are not projective-plane **vertex counts**: a Moore order d²+1 cannot equal q²+q+1 for q≥1 because q²<q²+q<(q+1)².

Root a diameter-two Moore graph. For each of the d neighbors take its d−1 leaves. Each pair of leaf branches is joined by a perfect matching. Between two specified branches, the direct matching together with all d−2 two-step transports through the other branches gives a sharply transitive set of d−1 bijections: one and only one reaches each target slot from each source slot. Petersen realizes this on two slots, with a nontrivial triangle return; Hoffman–Singleton realizes it on six; degree 57 would require 56 slots in 57 branches. These are not independent Latin tables: all have to come from one compatible system of matchings.

The [prior 56-slot holonomy classification](https://github.com/eliottcassidy2000/math/commit/6dbf0110c82b647e3c8d8308e85b864a3d442495) is substantially stronger than spectral integrality alone. In every root chart it leaves four primitive actions: A56, S56 and two rank-three Gewirtz actions. So if a hypothetical chart preserves a nontrivial slot graph, it is forced into the Gewirtz route or its complement, not an arbitrary product of simpler clocks. That is a precise conditional projective connection: the Gewirtz readout uses 56 hyperovals, with 21 point marks and 21 line marks from PG(2,4), and a transition may preserve or swap the two banks. A surviving action is not a construction of a compatible chart. The [group-of-derangements obstruction](https://www.mdpi.com/2227-7390/14/23/4318) is a separate restriction, not a proof of nonexistence of degree 57.

## A sharp structural limit on repeating the Hoffman–Singleton construction

Define a **clean two-bank chart**: partition a diameter-two Moore graph into two banks, each with at least two fibers. Within a bank, different fibers have no edges. Between any opposite fibers, the edges are exactly a perfect matching. No symmetry, field, or circulant assumption is made within fibers.

All fibers have a common size q. Pick two distinct fibers in one bank and fix a vertex in the first. Each opposite-bank fiber supplies one two-step route into the second. All q targets must occur exactly once because these pairs are nonadjacent and have unique common neighbors. Thus the other bank has q fibers, and symmetrically so does this one. Degree inside a fiber is k=d−q. Two distinct vertices of one fiber have no common neighbor in the opposite bank (by the matchings), or in a different same-bank fiber. Thus the internal graph obeys the diameter-two Moore pair rule, giving q=k²+1. Counting the whole graph gives 2q²=(q+k)²+1, hence q=2k+1. The only nondegenerate solution is k=2,q=5,d=7. The chart then has ten C₅ fibers; the supplied coordinate model verifies Hoffman–Singleton with the familiar pentagons and pentagrams and cross incidence y=mx+b.

Therefore **a degree-57 graph, if it exists, cannot be constructed by simply scaling this two-bank architecture**, even if the field labels are discarded and all the matchings are allowed to vary. This is a layout no-go, not a graph nonexistence result. It parallels the Fermat test: there, one integer supported two physically different path layouts; here, even if the fourth admissible degree becomes physical, it cannot inherit the clean layout of the preceding graph. To use the projective-plane cuts productively, track which marked slots and returns survive a move, and test compatibility on the resulting incidence relations.

Run replay.js for the marked, colored Fano exits and returns and the literal Hoffman–Singleton control.
