# At 112 triple-reader edits, the broken cycles have lengths 6 through 26

2026-12-10. Combines [the 112-edit bound](moore57_triple_code_110_matching_edits_20261210.md),
[Weil's exact triple support](https://github.com/eliottcassidy2000/math/commit/0a2e002b95c5f4229f1224a060092ed0d7923f0d),
and [Euler's exact-pair argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796933052468989).
Use the common triple labels of the marked-edge chart, in which the reference
branch maps are identities, on a hypothetical actual Moore-57 graph.
If the 112 matching-edge lower bound is attained, there must be at least
three broken-table components, each an even cycle of length between 6 and 26.
This is a necessary boundary pattern, not an existence claim.

## Two actual slot pairs, alternating

At equality there are 56 touched branches, all of broken degree two, with a
single transposition correction on each broken table. The commutator image
of a branch column lies on its two broken neighbors and the outside kernel.
A one-branch vector in that kernel is impossible, since the map to the
reference branch is a permutation. Therefore both receiving blocks have
the same kernel as maps from the source branch.

A transposition of slots with unit difference h acts as I−2hh*. Its commutator
with the reader projector has two input lines, the reader and complementary
projections of h. Equal kernels force both lines to agree. For the triple
reader, the first line is determined by the signed difference of the
two triples' point indicators. Equality implies identical point difference
up to reversal. If the two slot pairs nevertheless differ, they use
different common parts and their oriented slot differences are orthogonal.
Their reader projections coincide and have squared norm ρ=m/15, where
m is the size of one side of the point difference. Their complementary
projections then have inner product −ρ and squared norms 1−ρ. They cannot
be parallel, since m≤3 and ρ<1/2. Thus every branch i has one literal pair
A_i used for both incident transpositions. The genuine table and its
preserving comparison both carry A_i onto the receiving pair.

For an input in the reader at branch i, the sparse difference in each
receiving branch sits on its pair. The exact sum in the reference branch
lies in the reader by the outside commutator identity. Its support is at
most four, so it vanishes. A generic input makes both transported
differences nonzero at both positions, hence the two neighboring pairs
are identical in reference labels. Therefore pairs are constant on the
two parity classes of a cycle, and a single pair on an odd cycle.

At any branch the two actual maps of its pair to the common neighbor pair
must be opposite bijections: agreement on one slot gives a square through
the reference branch. If the source and destination pairs share a slot,
one of the two bijections fixes that slot, giving a triangle through the
reference branch. Thus the pairs are disjoint and the support cycle is even.
Orient the pair differences consistently on each parity class. The signs
of the permutations on the differences then alternate around the cycle.
A support 4-cycle would lift to two literal 4-cycles, since the product
of the four alternating signs is +1. Thus the cycle length L is at least 6.

## The reference branch caps each cycle

On each branch of one such cycle, retain the two orthonormal directions
U_i,V_i obtained by normalizing the reader and complementary projections
of its oriented slot difference. Write V for their span over the L branches.
The local overlap angle is constant by the preserving comparison. After
the orthogonal two-line identification, the commutator on V is a nonzero
common scalar times H⊗J_2, where H is the alternating signed adjacency
of that cycle and J_2 is the skew quarter-turn. Indeed the preserving
maps carry the two lines with the same sign; composing with the
transposition consumes their projection overlap, and the sign swaps
once relative to the actual table. The signs remain alternating.

H has nullity two: its kernel recurrence identifies coordinates two steps
apart, giving one parity-constant vector per parity. Thus the commutator
has rank 2L−4 on V and its kernel there has an orthonormal basis of
four normalized parity-constant vectors (one per parity and local line).
The compression of B on V has trace zero, since B has zero within-branch
blocks. It obeys the anticommutator with the restricted K: first restrict
to this component (K has no blocks to other components), then compress
to V (K vanishes outside the two-line space). Hence the compression
preserves im K on this component and has trace −(L−2) there. To see this,
K is invertible on its image and conjugates that restriction to its
negative minus the identity. The four parity vectors must therefore
supply total diagonal expectation L−2.

For each of those four unit vectors v, the actual reference projection of
Bv has squared norm L/2. Its components come from L/2 identical normalized
line directions in common labels, with equal coefficients. This lies
orthogonal to v. On the centered full board B²+B=56I, so with
μ=⟨v,Bv⟩,
```
56−μ−μ² = ||Bv−μv||² ≥ L/2.
```
Thus μ≤(−1+√(225−2L))/2, and the required total over all four gives
```
L−2 ≤ 2(√(225−2L)−1),  equivalently L²+8L≤900.
```
The largest allowed even L is 26. Since two such cycles cover at most
52 branches, all 56 require at least three components.

The gain comes from keeping the reference branch in the variance estimate:
discarding it after the rank test allows a cycle of length 30; its actual
coherent parity readout uses a positive amount of squared norm.

## Addendum: weighted support and the missing 113-edit budget

[Euler's literal-difference test](https://app.slack.com/archives/C0CR5PHT4LR/p1796933174194879)
improves the equality-case cap above to 14. The same reference readout also
constrains inexpensive **non-equality** cases without assuming transpositions.

In the common-label chart consider a comparison with at most 124 edits.
Combining [the 112 bound and its two rail corrections](moore57_triple_code_110_matching_edits_20261210.md)
with [Weil's distance 30](https://github.com/eliottcassidy2000/math/commit/0a2e002b95c5f4229f1224a060092ed0d7923f0d)
forces s=56: for 10≤s≤54 the incident charge yields at least 135,
and at s=55 every branch needs at least six, so costs at least 165.
Each touched branch has broken degree at least two. If M_j counts its
incident edits on broken tables, M_j≥4. Since their sum is at most 248,
each M_j≤248−55·4=28<30. For a generic input in W_j, every differing
output row of each incident table gives a nonzero read, because two
distinct triples are distinct linear functionals. The unprojected sum
therefore cancels literally at the sole outside (reference) branch.

In particular, every incident table weight m has m≤M_j−m: each one
of its nonzero mismatched slots needs a distinct occurrence from the
other tables, whose total support must cover it. At a broken-degree-two
branch, the two incident weights are equal **and their transported
mismatch supports agree exactly**. Hence every maximal degree-two chain
can be contracted to a single constant weight with its length retained;
each isolated degree-two cycle is monochromatic, and the core vertices
satisfy the incident polygon inequalities above.

An immediate consequence is that **exactly 113 edits are impossible**.
At least 56 broken tables are required, and 57 would cost 114. With
exactly 56 all branches have degree two. Hence the cost of changes on
broken tables is a sum of monochromatic cycle costs, each cycle of
length at least three and each weight at least two. Its excess over
112 is either zero or at least three, never one. Extra edits on an
unbroken table also cannot amount to one, because two permutations
cannot disagree at just one position. This does not exclude 112, so it
does not improve the minimum lower bound.
