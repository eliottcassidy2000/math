# Gilbreath: jointly price overlapping rib exits on one spine

2026-12-14. [Euler's skipped-sibling rule](https://github.com/eliottcassidy2000/abstract-structures/blob/41b7206da474c3f3ee93a3aca9df07fa18a94008/cards/marked-ray-escape/gilbreath-hot-rib-deleted-edges.md) and [Hadamard's origin toll](https://github.com/eliottcassidy2000/math/blob/b34fb2fa6a87ac10c5879498862220379fefddbc/research/gilbreath_marked_provenance_exit_toll_20261214.md) let a marked run charge any path from an interior seed. Here we price many such runs simultaneously. Two opposite effects occur: guards can charge **the same comparison** and must be combined by a maximum; the two cheapest directions of **different comparisons** can be mutually impossible on one staircase. The latter occurs on actual consecutive primes.

## Setup and exact certificate for the supplied guard data

Write F(i,j) for the difference apex of the gap interval [i,j]. Fix a target interval [i,j] and a candidate top origin s in [i,j]. A backward staircase removes one endpoint of the current interval at each step and ends at [s,s]. The height of the skipped sibling is the toll for that edge. By the two signed differences in |A−B|, the exact height at the target is the maximum, over s, of g_s minus the minimum full sibling toll along a staircase to s.

Take any bank of intervals J=[a,b] containing s, with two certified lower bounds L_J,R_J for the left and right ribs of J. The left rib consists of [a−1,v] for a−1≤v≤b; the right rib consists of [u,b+1] for a≤u≤b+1. Only use bounds at supported cells. For a maximal run of primes in one class modulo 2m, take J to be the internal half-gaps. With g_(a−1),g_(b+1) the marked outside half-gaps, the constant bounds

    L_J = min(r_L,m−r_L),  R_J = min(r_R,m−r_R),
    r_L = g_(a−1) mod m, r_R = g_(b+1) mod m

are justified by exact sign-orbit transport. Shannon's [bit-count bound](https://github.com/eliottcassidy2000/math/commit/e29be53b6b40aa4532deb1a61d72e95866e8ddab) and [Euler's two-height counter](https://github.com/eliottcassidy2000/abstract-structures/blob/de0820673c4d0f146347c4e63015fafc9503a874/cards/marked-ray-escape/gilbreath-two-height-rib-counter.md) can instead supply bounds varying along a rib.

Ignore any J already containing the target. The staircase first enters any other J when the last unsatisfied one of two inequalities becomes true: left endpoint ≥a and right endpoint ≤b. If the left inequality becomes true last, the skipped sibling is on the left rib, and vice versa. If a single step enters several intervals it costs only **the maximum** of their certified tolls. The total guaranteed bill is the sum of these per-comparison maxima. Its minimum B(s) over legal backward staircases is the sharp certificate obtained from this prescription. Every actual path's total sibling charge is ≥B(s), so

    F(i,j) ≤ max_(i≤s≤j) (g_s − B(s)).

In particular, if g_s−B(s)≤1 for every candidate s, this target is certified binary without computing its full difference cone. Constant guard data give the minimum below. For general variable bounds evaluate each edge at its actual endpoints, take the maximum charge on it, and use the ordinary shortest-path recursion on the interval DAG. One downward pass from the target can compute all the leaf bounds simultaneously: interval entry already implies the eventual leaf belongs to that interval.

## A graph-cut formulation for constant guard prices

For a fixed s, the left endpoint removals have a fixed order L_1,L_2,... and the right endpoint removals a fixed order R_1,R_2,... . Use only removals appearing in guards. Their interleaving is a binary matrix x_(u,v)=1 iff R_v precedes L_u. The conditions

    x_(u,v) -> x_(u+1,v)
    x_(u,v) -> x_(u,v−1)

are necessary and sufficient: the ones in each row are an initial segment of the right-removal order, and their lengths are nondecreasing. These lengths reconstruct an interleaving. Unused removals can be inserted in their side's order.

Each interval with both boundaries initially unsatisfied selects its left toll at x_(u,v)=1 and its right toll at x_(u,v)=0. If only one boundary was initially unsatisfied its charge is forced at that removal. For a left removal, use one auxiliary variable y at each distinct positive toll level t, constrained by x -> y for those guards with left price at least t. Pay the increment from the previous toll level when y=1. This sums to the maximum selected left price, counting a forced left toll by fixing its relevant y's. For a right removal use z -> x for the guards with right price at least t, pay the increment when z=0, and fix the z's required by any forced toll. This works because one selected right price means some associated x=0 and hence forces z=0. All other y/z can be set optimally. This reduces joint pricing to minimum weighted closure, hence one source–sink cut: implication arcs have capacity above the total unary weights, and unary penalties are arcs to or from the terminals. The monotone binary matrix here encodes **one and the same** path ordering, not independent local choices of cheaper directions.

For strictly nested guards with every left endpoint distinct and every right endpoint distinct, the entered comparisons are distinct and their lower bounds add. But arbitrary overlapping runs are not such a chain; even disjoint *charged edges* can yield incompatible cheap choices. Ordered endpoint transport in [Hadamard's Monge cut](https://github.com/eliottcassidy2000/math/blob/250af0b4878608b920b3ac84614f78f040ba908a/research/gilbreath_ordered_origin_monge_cut_20261214.md) is complementary: the guard construction supplies a shared edge weight before comparing different origins.

## An actual-prime crossing of cheap choices

The consecutive primes

    367883, 367889, 367909, 367949, 367957, 368021, 368029, 368047

give half-gaps indexed from zero (3,10,20,4,32,4,9). Modulo 20 in the prime tape the maximal marked run has interior J_1=[1,2], m=10; modulo 8 the maximal marked run with the shared gap 20 has interior J_2=[2,5], m=4. The bounds are (L_1,R_1)=(3,4) and (L_2,R_2)=(2,1).

Consider the entire seven-gap target and origin s=2. To enter J_1 on the cheap left requires removing right index 3 before left index 0. To enter J_2 on the cheap right requires removing left index 1 before right index 6. But left 0 precedes left 1, and right 6 precedes right 3. Those four comparisons form an impossible cyclic ordering. Thus the independent minimum 3+1=4 is not feasible. Both-left (cost 3+2) and both-right (cost 4+1) can be achieved by staircases. **The joint constant certificate is 5.** For this same marked origin, if only the two entering comparisons are charged but their actual rib heights are used, the minimum is 10 (order left, right, left, right, right, right). Using the full sibling charges gives 34. These are three different observables; the whole target's apex is 2, from a different origin.

For a finite replay, sieve to 368047, verify the listed primes are consecutive, and fill F(l,r)=|F(l+1,r)−F(l,r−1)| on the seven-gap array. Enumerate the binomial(6,2) staircases to origin 2. Score at first entry into each box, taking a maximum at a shared comparison; then separately score all skipped siblings. No finite check of the full conjecture is claimed.

## Transfer and remaining arithmetic

The [debt-cone ledger](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/05-knowledge/results/debtcones_20261020_endpoint_layers_zero_heavy_cones_annulus_idoneal.md) suggested reusing a first-exit charge at a named endpoint; [the Farey physical-arc test](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/05-knowledge/results/chanpak_decimal_kernel_20261122/E15-FAREY.md) retains the two flanks on one middle address; [Hadamard's linked Tate charts](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/research/hadamard_tate_linked_rank_two_gram_anchors_20261214.md) require one common comparison before concluding that separate local constraints can be met. Here the common object is a monotone order matrix.

This removes the need to guess which side every putative high spine crosses. It does not provide enough guarded intervals and tolls to certify the prime wall at all depths.
