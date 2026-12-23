# Exact minimal trapezoid count by convex-order curvature components

Cycle 49/223, 000034 (source protocol excluded; manifest title only). Refine [curvature efficient synthesis](https://github.com/eliottcassidy2000/math/commit/f8f962ffc2daf87c0526b7b16f669e1a738fc76f) from a factor-two bound to an exact combinatorial invariant.

For nonzero finitely supported f:Z→Z_≥0, zero at k≤0, let c(k)=f(k+1)−2f(k)+f(k−1). Form multisets P,N of positive and negative curvature atoms, each of size V. They have the same sum of positions (telescoping). A balanced block of atoms means signed submultisets P',N' with equal cardinality and sum, and such that their integrated hinge sum Σ_(a∈P')(k−a)_+−Σ_(b∈N')(k−b)_+ is nonnegative for all k. Equivalently the positive positions majorize the negative ones. Let C be the largest number of nonempty balanced blocks in a partition of the whole curvature atom multiset. Since P,N have disjoint supports, every block has size at least two on each shore.

## Exact theorem
The minimum number M of unit trapezoids g_{u,r,s} from the five-edge phase gadget required to synthesize f is exactly
                         M = V − C.

Upper: for every block, its integrated hinge profile is nonnegative, integer, finitely supported and zero below zero. The previous derivative-interval algorithm decomposes it into at most V_i−1 trapezoids. Sum these bounds over a maximal balanced partition, obtaining V−C.

Lower: suppose m trapezoids sum to f. Each contributes two positive and two negative named unit atoms, with equal sum of positions. At each location pair as many positive and negative atoms as possible, across trapezoids. Residual atoms are precisely P,N, with their sign and multiplicity. Draw one multigraph vertex per trapezoid and one edge for each canceled pair. A single trapezoid has disjoint positive and negative positions (r,s>0), so no loops. There are 2m−V edges. In any connected component, cancellation removes atoms with zero net cardinality and position sum, and the remaining signed atoms integrate to the nonnegative sum of the component's trapezoids. Thus they form a balanced block. They cannot be empty: a sum of nonzero nonnegative compactly supported trapezoid functions cannot vanish. So if the cancellation graph has c0 components then c0≤C. Since edges≥m−c0, we get 2m−V≥m−C, so m≥V−C.

Moreover every optimum decomposition yields a cancellation forest for ANY complete location-wise pairing: c0 must equal C, edges=m−C, and every component is a tree. This converts a geometric synthesis problem into a partition of divisor-like marked atoms, with no brute-force enumeration of graphs needed for the theorem.

## Both universal endpoint bounds really are sharp
If f is a union of V/2 disjoint unit pulses, then C=V/2, M=V/2. The upper extreme M=V−1 holds for all V≥2. To see this choose positive positions a_i=2i and negative positions b_i=i+(V+1)/2, for i=1,…,V. Ordered initial sums of a_i are strictly less than those of b_i for every proper initial segment and total sums agree. In the hyperplane Σa=Σb perturb rationally so that all 2V positions are distinct and every proper pair of equally sized nonempty subsets has unequal sum. Each forbidden equality is a proper hyperplane distinct from the full sum equality, so finitely many cannot cover the relative open set of strict inequalities. Multiply by a positive common denominator. Now the integrated integer hinge difference is nonnegative by the strict initial-sum inequalities (majorization), finitely supported, and primitive: no proper balanced block exists. Therefore C=1 and M=V−1.

Concrete integer examples (positive vs negative positions), checked all proper subset sums and sorted-prefix inequalities:
[{"V":2,"a":[214,390],"b":[248,356],"min":1},{"V":3,"a":[204,389,606],"b":[295,408,496],"min":2},{"V":4,"a":[181,392,604,784],"b":[326,474,571,590],"min":3},{"V":5,"a":[206,419,579,787,993],"b":[404,476,585,721,798],"min":4},{"V":6,"a":[222,419,591,792,1020,1197],"b":[449,572,665,726,828,1001],"min":5},{"V":7,"a":[205,405,614,809,1020,1208,1395],"b":[516,612,688,818,887,978,1157],"min":6}]
In the multi-prime architecture, the exact optimal number of five-site weighted graph gadgets is max_p(V_p−C_p), by CRT packing the individually optimal lists. This resolves the restricted architecture, not the unrestricted minimal simple-graph vertex count or an absolute arithmetic positivity theorem.

## Archive bridges
- [Erdős #50 weighted cancellation witness forests](https://github.com/eliottcassidy2000/math/commit/1d3dac8939d2e915190bc721742726bcf73f6e82): lost-prime witnesses require actual forest accounting.
- [Characteristic-free Smith wire forests](https://github.com/eliottcassidy2000/math/commit/2e1e30ce9ae5445bdace875d17845bfbdd5012a9): a forest is precisely the geometry in which cycle cancellation does not destroy an integral read.
- [Two-wing score fibre partition transfer](https://github.com/eliottcassidy2000/math/commit/f21862cd2bcb2d1ffdcbd566e3b54e42594c162b): split named surplus into actual components, not a sum of unrelated local counts.
- Recent Moore-57 break-divisor witnesses also expose the graph/forest distinction, although the present result is independent of Moore existence.