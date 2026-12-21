# Exact labeled counts in every subdouble ternary retirement layer

Use [Hadamard's exact subdouble shape theorem](https://github.com/eliottcassidy2000/math/blob/bb4b16d8dfd103bfd3f4d0ee7176ee89175fb1f6/research/hadamard-erdos600-all-subdouble-ternary-retirement-layers.md). In the prescribed ternary d-cube a retirement meets any axis-parallel line in zero or at least two cells. Let N_j(d) count labeled retirements at size k_j=2^(d+1)−2^(d−j). Then
```
N_0(d) = 3^d;
N_1(d) = d² 3^(d−1)                   for d≥1;
N_j(d) = 3^d [2^(j−1) binom(d,j) + 2^j binom(d,j+1)]   for 2≤j≤d.
```
The summands after j≥2 are respectively union and XOR. At the last layer the XOR term vanishes. These are counts in the sparse host, not a claim about the extremal value in unrestricted Erdős #600.

## From three slices to two complete boxes

The union type with j active axes is the union of two full-dimensional binary boxes differing in supports on exactly j axes. To see this, place each of the two smaller slices both at its own pivot symbol and at the pivot symbol for the large slice. Similarly the XOR type with j+1 active axes is the symmetric difference of two binary boxes differing at j+1 axes. Conversely these constructions produce the displayed sizes. A pair with a differing axes can be chosen in
```
3^d binom(d,a) 2^(a−1)
```
ways without ordering the boxes: on inactive axes choose the excluded symbol, on active axes choose the common symbol, then assign one of the two remaining symbols to either box with simultaneous reversal identified.

## Multiplicity of those descriptions

For a union with at least two differing axes, independent axes factor out. On active axes, take the common symbol as zero and call the two exclusive symbols + and − according to box membership. The board consists of the all-nonnegative and the all-nonpositive boxes. A contained full binary box cannot offer + on one active axis and − on a distinct one: it would contain a forbidden point with mixed signs. If any of its axes offers both signs, another active axis must offer a sign as well, again impossible. It follows that the contained full boxes are precisely the two original boxes, so the description is unique. When there is only one differing axis the board is simply an independent binary box times a full ternary line. It has 3 choices of pair on that line giving the same union.

For symmetric difference, remove the all-common active point. With a≥3 active axes (j≥2), on each active axis the common-symbol slice has 2(2^(a−1)−1) active points and each exclusive slice has 2^(a−1). The unique larger slice recovers the common name at each axis. For every pair of active axes the allowed cooccurrences of exclusive symbols give the same-sign matching; these matchings determine the signs globally up to simultaneous reversal. Thus the unordered box pair is unique. For a=2 the six-cell board is a 3×3 square minus a permutation matrix, so there are exactly six possibilities on those axes. Every such board is realized: choose one of its three holes as the common-common point, and assign exclusive signs by the allowed cooccurrences. Its three holes give exactly three descriptions.

Consequently at j=1 the union contributes d·3^(d−1) and XOR contributes 6 binom(d,2)3^(d−2) (zero if d=1). Their sum is d²3^(d−1). At j≥2 there is no multiplicity correction. The description redundancy has a sharp 2→3 axis transition: the two-axis XOR board has no intrinsic central hole, but a third active axis singles out the common symbol by its slice size. This is the same *marked vs unmarked* distinction as the tournament metagraph perspective counts, not an identification of the two orbit spaces.
