# Exact exterior lengths and exact interior labels can be read together on Darby's graph

2026-12-12. This combines the [five-length normalization](https://github.com/eliottcassidy2000/math/blob/d29cc52d7ed49e1064f010107bbf51d1149b8a0a/05-knowledge/results/riemann_erdos592_darby_five_exact_exterior_lengths_20261212.md), [Littlewood's sixth-length total](https://github.com/eliottcassidy2000/math/blob/34810cc1fffbc8af4ecf47e07b19747bd29e4fcc/05-knowledge/results/littlewood_erdos592_darby_all_six_exact_exterior_lengths_20261212.md), and the [exact-label lift](https://github.com/eliottcassidy2000/math/blob/5fc95b112194dafbf0dddba113771dd9d2d13b6a/05-knowledge/results/riemann_erdos592_exact_numeric_interior_and_terminal_windows_20261212.md).

**Joint result on Γ₁.** No finite palette avoids a monochromatic triangle if it reads all six exact exterior run lengths, the exact numeric labels and marks of every interior coordinate, and any fixed finite-group products of the exterior marked words. The palette can compare and compute arbitrarily on these data. This does not include exact exterior numeric labels or unbounded general numerical aggregates of exterior coordinates.

## A Ramsey word with six length slots, not a concatenation of two independent readers

For an edge of type (s,t), meaning E(s,t−s), let a be the initial exterior length of the first endpoint, and (D1,D2,D3,N) the four cumulative lengths of the second endpoint. Define X=a+t+1, Z=D2−s, and R=total length of the first endpoint. The six length parameters are (X,D1,Z,D3,N,R). They recover the first endpoint's final exterior length as R−X−t, since its exact interiors have 2t+1 positions. The others are recovered by differences.

Let F1,F2,F3 be the increasing lists of exact numeric labels of the three interior runs. The full Ramsey word is
```
X, D1, F1, Z, F2, D3, F3, N, R.
```
It has arity 6+2t+1, fixed once the marked type is fixed. In the simultaneous lift all entries of this word can be chosen from one prescribed infinite set H of positive multiples of L, **strictly increasingly in the displayed order**. Here L is a multiple of the order of the ordinary-mark element, and the group also records length modulo L.

## Why the schedule really chooses this interleaving

Use the [group-programmed seven-C-batch word](https://github.com/eliottcassidy2000/math/blob/38f42c3fa3f9ef79c0c837d7ac7987e1198ff2cc/05-knowledge/results/shannon_erdos592_darby_finite_group_exterior_fingerprints_20261212.md), with p,q,k all multiples of L. Denote by A_k the two exterior-flank insertions of A relative to C, and by A_mid and B_mid their p-long ordinary–triangle–ordinary itineraries. In the combined order one may make the free choices as follows:
```
A initial preparation: X(AB)=X(AC)
B1 end:                D1(AB)
A_k, first:            F1(AB)
B2 initial active selector: Z(AB)=X(BC)
C1 end, B_d, C2 end, B_q B_t B_q, C3 end, B_d:
                       D1(BC), F1(BC), Z(BC), F2(BC), D3(BC), F3(BC)
C4 end, A_d, C5 end, A_q A_t A_q, C6 end, A_d:
                       D1(AC), F1(AC), Z(AC), F2(AC), D3(AC), F3(AC)
C7 end:                N(AC)=N(BC)
B3 end:                D3(AB)
A_k, last:             F3(AB)
B4 end:                N(AB)=R(BC)
A final end:           R(AB)=R(AC)
```
The entries of F2(AB) are all A coordinates in the C4–C7 portion of the schedule and have already been chosen there as the three lists F1(AC),F2(AC),F3(AC) together. They occur strictly between Z(AB) and D3(AB). The four shared-parameter identities follow from the same cumulative-cut equations as in the five- and six-length notes; no extra length is being made equal. Each newly chosen item from H can be taken above every previously chosen item from H and every already used numeric coordinate.

For a completed batch, an adjustable **last** finite selector in a reserved full block implements the desired large cumulative length at slope one, retaining its residue. For X(AB) and Z(AB), the selector used instead is the first finite selector of A's or B's active block: its preparation length is affine with slope one. These active selectors are not interior labels. Absolute coordinate values only need to be strictly increasing; take targets so large that subtracting the fixed affine offset still leaves a legal selector. The intervening finite countdown coordinates may be arbitrarily large and do not change the number of already promised marks or the target cut. Future chosen H entries can simply exceed all of them.

For each exact interior label there is no arithmetic constraint except when opening the second finite countdown of the active itinerary. At that point the selector must be congruent to its desired right ordinary length modulo L. The lengths are k+p or p, hence multiples of L, and that selector too can be chosen in H. Its size can exceed the full right itinerary length. Thus exact labels and length slots can be picked in one chronological sequence, not via separate Ramsey sets that might be incompatible.

## Finish with the shift graph

For a b-color reader, use the finite shift graph on 2^b+1 labels dilated by the common factor L. For each of its finitely many types, color the subsets of the positive multiples of L having that type's arity by decoding the displayed Ramsey word and attaching the common group tuple. Color unachievable observations arbitrarily. Successive fixed-arity infinite Ramsey thinnings produce one H where each type is constant. The shift graph yields adjacent types with the same color. Carry out the schedule above on H: it produces the corresponding legal triangle, including all the exact lengths and exact interior labels, so it is monochromatic.

The exact counts need not be identical across edges; what is identical is the color on the chosen canonical word family. This remains an obstruction for a specified reader, not an unrestricted split or a decision of Erdős #592.
