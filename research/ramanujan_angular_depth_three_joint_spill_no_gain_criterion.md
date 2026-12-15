# A no-gain criterion for lower reciprocal input at depth three

In the terminal balanced rank-two transpose model at b=3, prescribe first-layer form f and let ρ be its finite-field weighted-power rank. The unrestricted joint support in layers two and three equals the [top-only optimum](https://github.com/eliottcassidy2000/math/blob/bfc394b0908f6a07d8f43db9954cb4ad997df29f/research/ramanujan_angular_terminal_top_only_joint_spill_optimum.md), ρ[(p−1)+(p−j)], under the sufficient conditions
```
p−j ≥ ρ(j−1),
p(p+1−j−ρ) ≥ ρ(p−1).
```
In particular this covers every nonzero binary quadratic over p≥5: ρ equals its symmetric matrix rank, hence is 1 or 2. This extends the [p=5, f=XY case](https://github.com/eliottcassidy2000/math/blob/c95041bd3dbb09a81f5918cd21ae7a690aa6df12/research/ramanujan_angular_quadratic_joint_spill_depth_three_unrestricted.md).

If top support costs at least ρ(p−1), adding the [separate middle-layer bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c9818bde29ef11e9e601f96d346e19dfe90fa4b7/sources/scalar-angular-prescribed-first-digit-each-layer-spill.md) of ρ(p−j) suffices. Otherwise the first hypothesis and [fiber bound](https://github.com/eliottcassidy2000/math/blob/91b64b57be1cbd7812aed4f4ccadaed8b66d6697/research/ramanujan_angular_transpose_terminal_top_spill_exact.md) allow at most ρ occupied top siblings. At least ρ separate roots have nonzero top reciprocal mass, so exactly one top sibling fiber is occupied at each active root. Its parent is the only middle child with nonzero top-input aggregate there.

Reduce top output mod p². At each root at least p−1 middle parents have empty top fibers, so pP(x)+C vanishes mod p² at p−1 children, where P mod p has degree ≤j from the middle reciprocal input and C is constant from the bottom input. Then p divides C, and P+C/p vanishes identically since p−1>j. The top coefficient forces every middle reciprocal root total to be divisible by p. The middle output correction from this lower input, divided by p, is therefore a genuine projective degree-j word c mod p. If c=0 each active root contributes a single translated power, costing p−1 children. If c≠0, it has ≥p+1−j nonzero roots, including ≥p+1−j−ρ inactive roots, each costing all p children. The second hypothesis again forces middle support ≥ρ(p−1). Add the independent top lower bound ρ(p−j); the top-only construction is a witness for equality. This is a scalar support statement, not a Lean comparison.

## Quadratic follow-up

The depth-three quadratic case is now the base case of two [all-depth proofs](https://github.com/eliottcassidy2000/math/blob/8d0018bdfe332afee7c2512f1c461c20920d263d/research/scalar-angular-unrestricted-quadratic-joint-spill-all-depths.md), [including a version through successive empty-block divisibility](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8c53755ca2f53ef916f9840bb10fded9ae73e04a/sources/scalar-angular-unrestricted-first-two-spill-layers-gap.md#all-depth-theorem-low-rank-words-remain-no-gain). The unrestricted quadratic cost over p≥5 is ρ[(b−2)(p−1)+(p−2)]. Use the results above as the higher-weight depth-three criterion, rather than as a limitation on the quadratic depth.

## Higher-weight follow-up

The depth-three criterion is complemented by [two all-depth sufficient tests](https://github.com/eliottcassidy2000/math/blob/931ba9a8eaea4dc561d08c701a4c652f519ba46d/research/scalar-angular-unrestricted-joint-spill-wider-all-depth-no-gain.md), [including the sparse-terminal test](https://github.com/eliottcassidy2000/math/blob/46b50f3194b93ce51d31a71ea6e0bbc5140a40c3/research/scalar_angular_unrestricted_joint_spill_sparse_terminal_regime_20261215.md). With delta=(j−1)rho and c=p−j, both require delta≤c; their other conditions are respectively 2delta≤p and p(c−1)>c rho+2delta−1. These do not assert optimality for every weight and word.
