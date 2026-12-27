# Arbitrary-order hidden dependence in one-phase mixed-radix labels

The [mixed-radix triangle](https://github.com/eliottcassidy2000/each-problem/commit/f61992d69796a342cc39e574af33c4237a4da918) shows pairwise independence without joint independence. This construction strengthens it to independence of **every proper subfamily**, at arbitrary order, with sharp maximum fiber and information bounds.

Let b_1,...,b_k≥2 be pairwise coprime integers, k≥3, indexing cyclically, P=product b_i. For uniform t in [0,1) define rates v_i=P/(b_i b_(i+1)) and labels
    A_i=floor(b_i {v_i t}).
Put Q=law of all labels, U=uniform over P possible tuples, B=min b_i. Then:
- Every proper subfamily is exactly jointly uniform, not just all pairs.
- Each full fiber has at most B of the P equiprobable grid atoms; the all-zero fiber has exactly B.
- If S is number of occupied cells, P/B ≤ S ≤ P-product(b_i-1).
- TV(Q,U)=1-S/P ≥ product(1-1/b_i).
- For every Rényi order alpha≥0 including infinity, log[P/(P-product(b_i-1))] ≤ D_alpha(Q||U) ≤ log B, with equality at infinity for the upper bound. Order zero is the log support deficit.
- If k fixed and B→infty, all proper subfamilies are independent while TV→1 and D_alpha=log B+O(log k). More generally TV→1 for k/B→0, and if sum of reciprocals of other b_i is o(1/B), all Rényi divergences equal log B+o(1), uniformly in order. Reverse KL is infinite whenever a cell is missing.

## CRT proof

Write t=(j+u)/P, j integer in [0,P), 0≤u<1. Then
    A_i = floor(j/b_(i+1)) mod b_i.
The u cannot change the integer quotient. Let r_i=j mod b_i. The r_i are independent uniform residues by CRT. The exact cyclic equations are
    r_i = (r_(i+1)+b_(i+1) A_i) mod b_i,
where each remainder is taken in its natural range. No continuous independent-phase assumption has been used.

If the label at index l is omitted, freely choose r_l in [0,b_l); the remaining k-1 equations uniquely determine r_(l-1), then backwards around the opened path, ending at r_(l+1). Every prescribed tuple of k-1 labels therefore has exactly b_l grid atoms; its probability is 1/(P/b_l), establishing uniform independent proper subfamilies.

If all labels are prescribed, choose a residue at a smallest radix index. The same backwards propagation forces every other residue; the final equation is a compatibility test. Hence at most B solutions. For the all-zero labels, r_i is the ordinary remainder of r_(i+1) modulo b_i, so r_i≤r_(i+1) for every i. Around a cycle this implies equality of all r_i, and any common residue 0,...,B-1 works. This proves exact maximum B, so D_infty=log B.

Each label changes only on the grid of order P/b_(i+1). Their union on the P-atom circle consists of the j divisible by at least one b_i. CRT counts its complement as product(b_i-1). Each consecutive wall interval contributes only one tuple, giving the stated support upper bound; the lower bound is from maximum fiber. Distinct wall intervals may revisit the same tuple, so the bound is not asserted as equality. Since all full masses are integers divided by P, each occupied cell has mass at least 1/P; thus TV equals the missing-cell fraction exactly. Monotonicity of Rényi divergence in the order, together with exact D_0=log(P/S) and D_infty, gives the simultaneous bounds. The union bound S/P≤sum 1/b_i proves the asymptotics. If one radix dominates the reciprocal sum, the lower and upper bounds differ by o(1), including at order zero; Q is also within o(1) TV of uniform on its actual support, since S≤(P/B)(1+o(1)) and every mass is ≤B/P.

## Independence complex with several disjoint circuits
Replace the cyclic successor by an arbitrary permutation pi with no fixed points, and set v_i=P/(b_i b_pi(i)). Each cycle depends only on its own independent CRT residues. On each cycle every proper label subset is uniform, full cycle is dependent (its all-zero mass is min b_i/product b_i, strictly greater than uniform). Thus the exact independence complex consists of subsets containing no whole cycle. This realizes all disjoint-union circuit obstructions by a single *actual* shared time; it does not claim realization of arbitrary overlapping hypergraph circuits.

## Exact replay
Six grids, 174,326 discrete time atoms, 78,254 exact marginal cells checked. For each omitted label every marginal cell count equals the omitted radix. Maximum full fiber and all-zero fiber equal min radix. Rows (radices; P; occupied cells; wall bound; maximum):
- (2,3,5); 30; 20; 22; 2
- (2,3,5,7); 210; 140; 162; 2
- (2,3,5,7,11); 2310; 1556; 1830; 2
- (2,3,5,7,11,13); 30030; 20228; 24270; 2
- (7,11,13,17); 17017; 5289; 5497; 7
- (11,17,23,29); 124729; 23069; 26169; 11

Reproduce by looping j=0,...,P-1 and computing each A_i=floor(j/b_(i+1)) mod b_i; tabulate full and each single-deletion tuple. This exact integer replay uses no time sampling error.

## Archive connections and limit
The [composite fixed-radix valuation theorem](https://github.com/eliottcassidy2000/each-problem/commit/7db1b02eba4349c81a68dd186559409f5c5cacd2) has a common elimination order; mixed radices permit an arbitrarily large minimal obstruction cycle. The [two-type Farey AP collar](https://github.com/eliottcassidy2000/math/commit/c1eff0228c0f14e5ed46af8682df740e5246f2cd) has no high-order cross-denominator interaction; this example explains why a distinct mixed sector compiler cannot inherit that absence simply by testing proper marginal laws. The [minimal restricted-sumset AP rigidity](https://github.com/eliottcassidy2000/math/commit/b07eb14406be622415fdb8e1a71e20ae0149cd0f) needs actual interleaved compatibility, likewise here a deleted predecessor removes a global closure condition. The [reflection-fixed tiling entropy law](https://github.com/eliottcassidy2000/math/commit/3aeb5edf0aa533ec6b349db91a2c0c5357431c92) quantifies a nearly uniform class law despite huge fibers; the present fiber cap and wall bound instead force large information deficit despite complete proper marginal agreement. These are distinct mechanisms. No unrestricted LRC, Collatz or Gilbreath implication follows.