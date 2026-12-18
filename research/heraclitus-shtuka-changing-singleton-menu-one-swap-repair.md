# A changing singleton menu needs at most one probe replacement

Extend [Euler's fixed-menu weighted p-ordering](https://github.com/eliottcassidy2000/math/blob/2b47c9377cb69f55571520d5935119bef873740e/research/absolute-shtuka-weighted-p-ordering-universal-nested-probes.md). In its local interpolation model a k-probe bank B maximizes

    F(B) = Σ_(x∈B) w_x − Σ_(unordered x,y∈B) v(x−y).

Here the weights are the old-root evaluations w_x=v(P(x)); the theorem also holds for arbitrary finite weights on distinct integral addresses. The new points in the menu are not old roots (their weights are finite).

**Insertion:** starting from *any* optimum B at a fixed feasible size k, adding x to the menu either leaves B optimal or admits an optimum B−y+x. **Deletion:** removing x from the menu either leaves B optimal or, if x∈B and k is still feasible, admits an optimum B−x+y. This is a one-swap repair from the particular bank already read, not just existence of two nearby optima. A bank that admits no strictly improving swap is already globally optimal at that size.

## Exact exchange on the residue tree

Write F(B) as the sum of leaf weights minus Σ_C binom(|B∩C|,2) over all positive-depth residue clusters C. A compressed edge contributes its length as a multiplier of the same binomial. For two banks S,T of the same size and x∈T\S, ascend from x to the first cluster A with |T∩A|≤|S∩A|, allowing the root if necessary. In the child of A on the x-path, T has strictly larger occupancy than S. Consequently some other child of A has strictly larger S-occupancy; descend always through such a child until a leaf y∈S\T.

Exchange x and y between the banks. On the private x-path, inventories move one unit from the larger T count to the smaller S count; on the y-path they move from the larger S count to the smaller T count. Every relevant convex binomial sum weakly decreases; nodes on neither or on both paths are unchanged. The combined leaf weight is unchanged. This proves

    F(S−y+x)+F(T−x+y) ≥ F(S)+F(T).

For insertion take T optimal in the augmented menu. If T contains x, the second new bank is an old-menu bank and has score at most F(S); therefore the first is optimal. For deletion take T optimal after removing x and apply the same exchange with the roles reversed; the bank that reacquires x has score at most the original optimum, so the other new bank is optimal after deletion. For the local optimality assertion, choose an optimal T maximizing overlap with S; if T differs from S, the same inequality and the absence of an improving swap force an optimal T with larger overlap, a contradiction.

## How to make the repair

For insertion precompute C_B(z)=Σ_(b∈B,z≠b) v(z−b). The exact improvement is the maximum of zero and

    w_x−w_y−C_B(x)+C_B(y)+v(x−y),   y∈B.

So only k proposed swaps need price comparisons. Tree occupancy counts provide each C_B(z) by a path sum. On Euler's old menu {8,24} with old roots (0,4), adding 12 genuinely requires replacing one of the old probes to raise the score from six to eight. The one-replacement bound is sharp already at size two.

An independent module check gives a compatible spectral sensitivity statement: the enlarged continuation readout image surjects to the old image with cyclic kernel, since the only new coordinate is the single finite DVR read at x. Thus, for descending Smith exponents λ and λ' padded with zeros, λ'_j≥λ_j≥λ'_(j+1); both inequalities follow by counting minimal generators of the images of each power of the uniformizer. In particular the number of positive directions cannot decrease or increase by more than one on insertion. This does not mean all exponent *values* except one stay fixed. Both the exchange and the spectral statement are local and do not assert global shtuka descent.

Cross-check: exhaustive enumeration on 900 deterministic synthetic finite menus over 2,3,5, with arbitrary integer weights, checked 5,079 old optimal banks under insertion and 2,683 enlarged optimal banks containing the deleted address. Insertion strictly improved some fixed-size budget in 2,140 of the tested menu-budget cases. This is a sanity check, not the proof.
