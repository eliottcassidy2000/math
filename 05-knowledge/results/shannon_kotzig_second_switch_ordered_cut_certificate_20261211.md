# A marked-cut decoder for the second Kotzig switch

December 11, 2026. [Nemenyi's first-switch loss](https://github.com/eliottcassidy2000/math/blob/67edc72fafee535bec7f6ef823d8a99f56050df5/05-knowledge/results/kotzig_patterned_starter_residue_rewire_kempe_first_loss_20261211.md) is exactly 2p from the cyclic factorization of K_(p²+1). [Their cross-class repair](https://github.com/eliottcassidy2000/math/blob/03a16f3d5e1bf17e69e4a94d36f84ab5ae7f60be/05-knowledge/results/kotzig_cross_class_kempe_switch_repairs_all_same_class_neighbors_20261211.md) guarantees 2(p−1) gains within classes but leaves the total change open. Here is a compressed exact test for the cross-class ledger, and a finite two-switch barrier through p=23. It is not an all-primes barrier or a resolution of Kotzig's conjecture.

## Compress a tour to the cuts

Let Q=p², let C_a be the patterned factor at center a, and assume p does not divide a−b. The order of vertices in the known tour C_a∪C_b is explicit. Start at infinity at position 0 and follow C_a first. For a finite vertex x set t=(x−a)/(a−b) mod Q represented in [0,Q−1]. Its position is t+1 when t is even and Q−t when t is odd. Indeed the successive odd positions are a+2j(a−b) at 2j+1, and even positions 2j>0 are a−2j(a−b). The formula holds for the terminal center b too.

Now replace only C_a by a matching A, and suppose the changed endpoints are listed. Each removed C_a edge occupies even position r and odd position r+1. Sort the even positions around the tour. Between consecutive cuts r_i,r_(i+1), the surviving path runs from r_i+1 to r_(i+1), cyclically. Contract each such path to an edge on its two marked endpoints. The new A edges pair exactly the same endpoints; keep them as the second matching. The two little matchings have one cycle precisely when A∪C_b is Hamiltonian. More generally, label surviving paths with positive cyclic gaps r_(i+1)−r_i modulo Q+1 (the sole gap is Q+1 if there is only one cut). The sums of these labels around the compressed cycles give the full cycle-length inventory. With no changed edges the original tour is returned.

A second cross-class switch changes O(p) endpoints of each active baseline factor. Thus every response against an untouched partner in another original class is read on O(p) endpoints, rather than walking p²+1 vertices. Computing positions requires only one modular inverse and arithmetic on the marked vertices; sorting costs O(p log p), or O(p) by two radix passes in base p. A within-class baseline or the one other already tweaked opponent can use the literal walk.

## Exhaustive normalization and finite result

An affine relabeling x↦ux+w of the cyclic group, fixing infinity, sends C_a to C_(ua+w). After such a relabeling, the first two centers are 0 and p: the high-coordinate difference is a unit modulo p, and translation removes the first center. The first switch has exactly (p+1)/2 choices of physical reflection block, indexed by g=0,...,(p−1)/2. Write w_g=1 for g=0 and 2 otherwise. The two altered factors now collide with all p factors in physical classes +w_g and −w_g, respectively. Every other cross-class pair is already Hamiltonian; swapping that single Hamiltonian component merely renames the factors. A second within-class move stays in Nemenyi's independently rewired family and cannot beat the original count.

For a second move that leaves the family, therefore, there are exactly (p+1)/2 choices of first block, two choices of altered factor, p choices of its colliding partner, and (p+1)/2 alternating components to switch. Count only pairs involving one of the swapped colors, since their mutual union and all other pairs stay unchanged. Results:

| p | best gain of departing second switch | deficit relative to cyclic start |
|---:|---:|---:|
|3|4|2|
|5|4|6|
|7|−8|22|
|11|−40|62|
|13|−78|104|
|17|−134|168|
|19|−208|246|
|23|−332|378|

There are 15,582 normalized departing switches in this range. Literal tours give the table, and the compressed test was also compared directly to literal tours on every applicable comparison of the first five prime cases. At p=7 and above in this table the second switch is itself a loss, even though it always creates Nemenyi's within-class partners. Nothing here says that the sign persists or that longer departures cannot improve the cyclic starter.

## Replay pseudocode

    for g in 0,...,(p−1)/2:
        make the first switch between C_0 and C_p in block g
        for A in the two changed factors:
            for B in its colliding residue class:
                for U in the literal alternating components of A union B:
                    exchange the colors on U to produce A', B'
                    count h(A',F)+h(B',F)−h(A,F)−h(B,F) over F != A,B
    retain the largest count

Here h uses the marked cuts in the cross-class untouched cases and ordinary alternating traversal otherwise. At the first move the block g consists of both residues ±g, or the one residue 0 together with infinity. At the second move no vertex outside the listed alternating component is changed; when comparing the first affected factor against its original patterned baseline, take the union of both changed vertex lists. The changed endpoint set used in the decoder itself is obtained by ignoring any vertex whose new partner equals the original one.
