# A fixed Frobenius pair identifies a packet rectangle, not just its presence

In the conditional Moore-57 90-site equality layout, write K=N₊XN₋ᵀ for the pooled grid after subtracting its constant baseline. The two 45-by-90 incidence banks have distinct 5-blocks with intersections at most one and each anchor is used by ten packets. Work with K modulo 2. A unit rectangle switch on unordered pairs (i,j) and (s,t) changes it by (N₊[:,i]+N₊[:,j])(N₋[:,s]+N₋[:,t])ᵀ. This note extends the [fixed ten-bit presence sketch](https://github.com/eliottcassidy2000/math/blob/7d136a457e37171cd59b64bd8acee23fb88df371/research/moore57-support90-universal-fixed-switch-sketch.md) to *identification* before the erased labels are known.

**Result.** Forty fixed binary linear output bits identify any one formal unit rectangle from the change of sketch. They detect the sum of any two distinct rectangles, including overlapping ones. This is a statement about pooled measurements, not a claim that any of these changes yields a second Moore completion.

## Pair-separated marks on both shores

For each shore choose anchor weights in F=GF(2²⁰). Require that the sums of packet labels over all two-element subsets of the 90 blocks be nonzero and distinct. Failure would mean that the sum of labels over a subset of size two or four is zero (common blocks cancel in characteristic two). Such a constraint on the anchor weights is nonzero: in a selected collection of at most four blocks, any one block meets the others in at most three of its five anchors, leaving a private selected anchor. This uses only the low-weight part of the geometry; the [six-star binary obstruction](https://github.com/eliottcassidy2000/math/blob/4583f917b2b61a2246f221e751495400ec34e76f/research/moore57-small-degree-aware-margin-patches-odd-primes.md) cannot occur in these constraints.

As in the single-switch proof, assign each forbidden zero-sum constraint to its last anchor with nonzero coefficient. At any fixed anchor, at most these many size-two or size-four supports have odd incidence there:
```
10·80 + 10·binom(80,3) + binom(10,3)·80 = 832000 < 2^20.
```
There are ten containing blocks and 80 others; in a four-set the odd counts are one or three. After earlier weights are chosen, each assigned constraint forbids just one field element. The greedy algorithm therefore succeeds on both shores independently.

## Two moments, both linear on the actual grid

Fix the resulting weight vectors u,v and record the two field elements uᵀKv and uᵀK(v²), where v² means entrywise squaring. If the unit rectangle has nonzero pair labels a and b on the two shores, the two changes are
```
s₁ = ab,          s₂ = ab².
```
The second identity holds because squaring is additive in characteristic two, so forming it costs only another **linear** weighted pooled read, not the square of an observed grid entry. Decode b=s₂/s₁ and a=s₁/b. Pair separation returns both unordered packet pairs. Two different unit rectangles have distinct outputs, so their sum is never invisible. Repetition of the identical rectangle is zero in this parity model and cannot be detected. A lone switch orientation is likewise invisible modulo two. No guarantee is made for three or more switches.

This is the two-row Frobenius/Moore-matrix separation mechanism, also used in [rank-metric code parity checks](https://www.aimsciences.org/data/article/export-pdf?id=6aabc84a9ae74b3118d5ea94#page=4), with the named incidence closure above replacing unrestricted symbol labels. It complements [the singleton-sign gap](https://github.com/eliottcassidy2000/abstract-structures/blob/9084c572c24e7043daa2b802b98bce9160b84741/concepts/local-update-global-read/singleton-sign-gap.md): avoiding a real ten-column transversal and avoiding binary two-/four-column collisions are different problems.

## Counting floor and next regime

The distinct pair vectors are genuine: two different pairs on one shore would need a zero two- or four-column sum, excluded by the private-anchor argument. Nonzero decomposable tensors over F₂ are equal only when both factors are equal. There are therefore binom(90,2)²=16,040,025 genuinely different formal rectangle changes, in addition to zero. A linear sketch detecting both single switches and sums of two distinct switches must distinguish all these possibilities, hence costs at least **24 bits**, regardless of how its weights are chosen.

The 24–40 bracket is for identification or double-switch detection with fixed weights. It does not strengthen the earlier seven-to-ten bound for detection of one. The independent [44-bit construction](https://github.com/eliottcassidy2000/math/blob/8641385ac1d785280650a9ac0b9c0decc93b0e13/research/ramanujan_moore57_universal_pooled_switch_sketch.md) uses the same two moments; the 40-bit count above charges each constraint to its last active anchor.

## Exactly which three distinct switches can cancel before compression?

In characteristic two, three nonzero rank-one matrices sum to zero precisely when they share a factor on one shore and their three opposite factors sum to zero. To see this, take the sum of the first two. If both pairs of factors are independent the sum has rank two, so cannot equal the third. If one pair of factors agrees, their sum keeps that factor; equality to the third uniquely determines its two factors over F₂.

Apply this to distinct formal rectangles in the pooled grid. Equality of pair vectors means equality of the unordered packet pairs (the private-anchor argument). On the opposite shore the sum of three pair vectors is the sum of the incidence columns at the labels of odd degree in the graph of three packet-pair edges. The opposite edges are distinct. If the odd-degree set is empty, they form a triangle. Otherwise the odd-degree set must have six vertices: sets of size two or four cannot have zero anchor incidence by the private-anchor argument. Six odd vertices require three disjoint edges. For their six named block columns to sum to zero, each block's five anchors must be shared one apiece with all five other blocks, since no pair shares two, and every point in the sum must occur an even number of times. This is exactly the 15-anchor K₆ star bank. Conversely both constructions cancel.

Thus the only parenthesized triples of distinct rectangle switches giving no pooled parity change are a common pair on one shore and either a triangle of opposite pairs, or a matching of three opposite pairs covering the six stars. The triangle already cancels as a formal packet matrix; the six-star case is specifically a pooled parity kernel, not a statement about integer pooling or actual configurations.

## An 84-bit fixed test for all nonzero pooled sums of at most three switches

Use greedy anchor weights in GF(2²⁸), preserving every **nonzero** sum of 2, 4, or 6 distinct packet columns on each shore. A zero incidence sum stays zero, as it must. For each anchor the extra six-set constraints contribute at most
```
10·binom(80,5) + binom(10,3)·binom(80,3) + binom(10,5)·80.
```
Together with the 832000 old constraints this is 251111520, less than 2²⁸. Take the three linear pooled moments with second-shore weights v, v², v⁴. For up to three rectangle terms these give sums of a_j b_j, a_j b_j², a_j b_j⁴. If the selected b_j are independent over F₂, the Frobenius columns have full rank: a nonzero linearized polynomial of degree at most four cannot vanish on a three-dimensional F₂-subspace (eight elements), and the two- and one-column cases follow by the same argument with the first two or first row. If the b_j are dependent, choose a binary basis and combine the a_j coefficients according to the binary dependency relations. Vanishing of all three moments forces each combined coefficient to vanish.

The greedy weights preserve all zero and nonzero sums of at most three pair vectors, on either shore, so this collation is exactly the collation of the original anchor vectors. The combined coefficients vanish if and only if the original pooled matrix was zero. Thus the only triple cancellations of this 84-bit sketch are the intrinsic ones above. This still does not identify a pair of switches or prove a larger Moore claim.
