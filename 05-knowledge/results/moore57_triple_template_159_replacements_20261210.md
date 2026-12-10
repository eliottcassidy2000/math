# The triple-template Moore bound reaches 159 edits

2026-12-10. Strengthens [the spectral repair 155/157 bound](slack_seminar_moore57_spectral_repair_155_replacements_20261210.md). A hypothetical Moore-57 matching bank in the common marked-edge chart needs at least **159** matching replacements from the eight-symbol triple template. This is conditional on an actual Moore bank.

## Fifty-six touched branches: the spectral defect cannot be a triangle

Use the comparison reader adjacency C and its nonzero spectral defect
H=C²+C−56I on the 399-dimensional centered reader. In the preceding
proof, the diagonal blocks and the reference row of H vanish, its
support graph has minimum nonzero degree two, and every support edge
ij has x_i+x_j≥14, where x_i=(M_i−8)_+. If R≤158, the same excess
bound gives Σx_i≤25: there are h≥17 noncheap vertices since
c≤floor(R/4), and Σx_i≤4(2R−280−h)/3.

Hence no support cycle of length at least four exists (sum its edge
inequalities). The support must be one triangle. Here is the elementary
count that excludes a collection of triangles: two disjoint triangles
cost at least 42; two meeting only in one vertex of weight x cost at least
x+2max(14,28−2x)≥35; two sharing an edge give a four-cycle. Any finite
simple graph of minimum degree at least two with at most one simple
cycle is just that cycle: any extra connected part would have a leaf
or produce a further cycle. Apply this to the non-isolated support.

On the only triangle i,j,k, reference transport is the identity, so
commutation CH=HC evaluated at the reference row gives zero sum of
each block column of H. Symmetry and zero block diagonals imply its
triangle blocks are ±A, for one nonzero skew-symmetric A. For every
outside branch o, the j column of CH=HC similarly gives
(C_oi−C_ok)A=0.

There are at least 54−floor(M_i/2)−floor(M_k/2)≥34 outside branches
where both comparison tables here are actual Moore tables. The resulting
relative permutations C_ok^(-1)C_oi on the full slot spaces send any fixed
slot in branch i to distinct outputs in branch k as o varies, by no
squares. If a vector has identical images under all these maps, it is
fixed by the group obtained by dividing out one relative permutation.
Each orbit has size at least 34, because the relative generators already
give that many distinct images of every slot. On 56 slots the action is
transitive. Its only fixed vectors are constants, so a centered column
of A must vanish. Contradiction. Thus R≥159 on this rail.

## Ten touched branches: cost 31 is impossible

The [155 bound](slack_seminar_moore57_spectral_repair_155_replacements_20261210.md)
already ruled out cost 30 at any of these ten branches. To exclude 31,
we use a second distance of the triple code.

The [minimum-support proof](https://github.com/eliottcassidy2000/math/commit/0a2e002b95c5f4229f1224a060092ed0d7923f0d)
also classifies its equality lines: weight exactly 30 occurs only on
the 28 lines of point vectors e_a−e_b. Indeed in the largest-multiplicity
case analysis, multiplicity ≤2 has weight ≥38, multiplicity 3 has weight
≥31, multiplicity 4 ≥32, multiplicity ≥7 ≥35, and the nonzero-majority
case for multiplicity 6 gives ≥35. For multiplicity 5 with majority
zero, the 30 two-majority triples are supplemented by at least one
nonzero one-majority triple (three nonzero outsiders cannot all pair
to zero). With nonzero majority, the only ≥30 counts needing a strict
check are when exactly one outsider equals −2a: pairing that outsider
with either other one gives further nonzero one-majority triples, since
neither other outsider equals a. If there are two such outsiders,
the proof already gives 35. This leaves only six zeros and two opposite
nonzero entries.

Consequently a subspace of the triple reader supported on ≤31 slots has
dimension at most one. If it contained a two-plane, at each nonzero
coordinate on that plane its kernel line would give a word of weight
at most 30, hence exactly 30. The plane would have exactly 31 active
coordinates, with 31 distinct kernel lines (a repeated line would give
weight ≤29), more than the 28 possible minimum lines.

Now fix a source with 31 moved positions across its broken tables. At
each of the 47 outside branches the sum of transported raw discrepancies
lands in a fixed set of ≤31 slots in its reader. It is either the zero
operator or has rank one by the preceding result. At least 17 outside
branches have a nonzero operator: for a generic input, choose a nonzero
spike; at any outside branch where the operator is zero that spike needs
a distinct colliding mate from another branch, and there are at most
30 such mates. A given mate can meet it at most once.

At every nonzero outside branch the 31 original moved positions must
occupy at least 30 slots, so there is at most one collision of two
positions. Every raw position functional is a nonzero signed difference
of distinct triple-indicator vectors. If all 31 are parallel then all
discrepancies are products of disjoint swaps, as in the preceding note,
and the cost is even. Otherwise choose one nonzero outside branch.
At least 29 of the functionals share its image line under the
rank-one reading (the untouched positions); no other line can contain
29. There cannot be exactly one exception to this common input line:
raw position functionals sum to zero within each discrepancy
permutation, so a sole exceptional summand could not be canceled.
There must be exactly two exceptional position functionals. For every
nonzero outside reading they must collide with **each other**; if either
were read separately, the unique rank-one line could not accommodate it.
But those two positions may collide at most once, or never if they
belong to the same receiving table. This contradicts the 17 readings.
Thus each of the ten touched branches costs at least 32, giving R≥160.

The other touched-branch counts already cost ≥165 in the signed support
test. Combining the two remaining rails yields 159. The new ingredients
are the fixed-vector test on a triangular spectral defect and the
two-dimensional support gap of the triple code.
