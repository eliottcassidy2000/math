# The next Kummer socle flag is a uniform symmetric nullity, not an independent overlap

2026-12-22. Combine [Heraclitus's unique twisted rank-12 projection](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/heraclitus-erdos-star-independent-twist-unique-rank12-projection.md) and [Parmenides's exact first-kernel flag distribution](https://app.slack.com/archives/C0CR5PHT4LR/p1797929126644259), with the [all-rung completion theorem](https://github.com/eliottcassidy2000/math/blob/1733e9401a644a4fd84906d5e3e3d0072d4fa3ff/research/shannon-polarized-rational-kernel-canonical-completion-all-rungs.md). This computes the actual next **geometric continuation** weight of each arithmetic projected rank; it is not a census of all rational third-stage kernels.

## General flag law for multiplier 16

Let g be the source genus; K a self-dual multiplier-16 character-isogeny kernel with paired exponents (0,4)^s, (1,3)^m, (2,2)^l, and assume K contains A[2], so s=0 in that initial paired description. To avoid ambiguous notation below let t=dim S with S=4K, and assume after first H the residual multiplier-eight paired types are (0,3)^(t-a), (1,2)^(g-t+a), where a=dim(H∩S). These hold in the genus-17 star with t=9, g=17 (and more generally whenever the first residual type has these two types). Put R=K[2]∩2K=S^perp.

Fix any admissible projected W⊂R, dimension w, and b=dim(W∩S); choose a first Lagrangian H⊃W. The number of H with given a is
    [t-b choose a-b]_2 Lag(g-w-t+b)
      * 2^[(t-a)(g-w-t+b)+binom(t-a+1,2)].
This is Parmenides's intersection formula in W^perp/W. Every such H has 2^binom(w+1,2) admissible rational second-lift subgroups H2 projecting onto W, by the simultaneous shear criterion.

Let K'=K/H in B=A/H, P=image(A[2]) in B[2], and set L0=K'[2]∩2K'. L0 is a Lagrangian since the residual multiplier-eight type is (0,3),(1,2). Its projection to H under B[2]→H (multiplication by two on a lift to A) is exactly T=H∩S: 2(2K)=4K=S and every h in T has such a lift. Its vertical space is consequently T^ann. Note R'=4K'=image(S) has dimension t-a, lies in L0, and is the forced radical of K'[2].

For H2 the projection is W and the vertical space is W^ann. The projected intersection U=W∩T=W∩S has dimension b. Choose a symplectic chart splitting the sequence. The difference between the two graph lifts restricted to U is a symmetric bilinear form D on U. A vector u∈U lifts to an intersection point iff it pairs to zero against every element of U under this difference, equivalently u∈ker D: the differences in vertical lift lie in W^ann+T^ann=U^ann. The remaining vertical intersection is (W+T)^ann, of dimension g-w-a+b. Since unrestricted second graph lifts are all symmetric forms on W, their restrictions to U are uniform symmetric forms on U. Thus

    dim(H2∩L0) = g-w-a+b + nullity(D),
    j=dim(H2∩L0)-dim R' = g-t-w+b+nullity(D).

The residual multiplier-four balanced type has multiplicity j, so the number of final geometric continuations is Lag(j). Crucially **j's distribution does not depend on a**, even though the first residual type does. The complete joint flag law is the product of the first-H count and 2^[binom(w+1,2)-binom(b+1,2)] times the symmetric b-matrix rank census. This is a literal joint overlap calculation, rather than a product of unrelated random intersections.

## Exact top families

For the twisted unique projection (w,b)=(12,7), c=g-t-w+b=3, and a=7,8,9 have counts 69,120 / 6,480 / 135. Put r=rank D, j=10-r. Symmetric 7-matrix rank counts and total partial chains are:
|r|j|matrix count|partial chains|
|---:|---:|---:|---:|
|0|10|1|85270029444726128640|
|1|9|127|10829293739480218337280|
|2|8|10668|909660674116338340331520|
|3|7|330708|28199480897606488550277120|
|4|6|5291328|451191694361703816804433920|
|5|5|37039296|3158341860531926717631037440|
|6|4|112881664|9625422813049681425161256960|
|7|3|112881664|9625422813049681425161256960|

The total 22,889,499,237,128,485,136,593,059,840 agrees with Heraclitus. Each has at least one rational complete continuation, while all its geometric completions total
    8393154920256505509845074950959923200.
In the unweighted rational partial chains, j=3 and4 tie for mode. Weight each by its actual geometric continuations and j=10 now has **87.185693%** of the mass, although nullity7 required the unique zero symmetric matrix. Average geometric completions per rational partial chain is 366681456.5625. These are not assertions of rationality of all those geometric branches.

For the three untwisted rank-14 projections, (w,b)=(14,6), c=0, a=6,7,8,9 counts 64 /56 /14 /1 per projection. The symmetric rank counts are 1,63,2604,39060,291648,874944,888832. The three rank-14 families have exactly 16428751778957853043397273541672960 rational partial chains and 225863249554852202289987125898117120 geometric completions, average 13.748046875. The weighted modal j is4 rather than0.

## All-rank continuation partition law for a fixed W

The symmetric rank recursion is elementary: from an n-by-n form of rank r, border by v,c. If v is in its image (2^r choices), the two diagonal choices produce ranks r and r+1 once each. Otherwise both choices produce r+2. Equivalently the nullity distribution is [b choose k]_2 times the number of nonsingular symmetric (b-k)-forms divided by 2^binom(b+1,2).

For c=g-t-w+b>=0, a closed average over symmetric D follows by q-binomial expansion:
    E Lag(c+nullity D)
     = Lag(c) sum_(d=0)^b [b choose d]_2 2^[d(c-b+d)].
Indeed the expected number of d-subspaces in ker D is [b choose d]_2 2^[-bd+d(d-1)/2], since insisting on annihilating a fixed d-subspace deletes that many matrix bits. Expanding Lag(c+k)/Lag(c) by Gaussian binomial and substituting proves the formula.

A large-b regime now distinguishes two phases. With fixed c>0 and geometric-completion weighting, the distribution of rank r of D converges to the normalized sequence
    2^(-cr) / prod_(1<=i<=floor(r/2))(1-4^-i), r>=0.
For fixed r, count forms of rank r by choosing their kernel then a nonsingular form on the quotient; the known nonsingularity proportion is sigma_r=prod_(odd i<=r)(1-2^-i). Multiply by Lag(c+b-r) and divide by Lag(c+b). The leading exponent is -cr and all remaining products yield the displayed factor. The normalized finite weights are dominated by a constant times 2^-cr, so dominated convergence applies. For c=0 the same factors stay bounded and converge to a common constant away from the endpoints as r,b-r grow: the normalized rank r/b tends to uniform on [0,1]. Thus different lower-rank socle geometries produce near-zero rank concentration versus a macroscopic uniform rank profile, even though each symmetric graph lift individually remains equally likely before geometric weighting.

## Three archive lenses

- [Critical Haar symmetric determinant-tail recursion](https://github.com/eliottcassidy2000/math/blob/f8e51ec2f132ba68b1ad408835424770b0b16140/05-knowledge/results/riemann_critical_haar_symmetric_exact_truncation_and_det_tail_20261211.md) computes the exact residual nullity under a symmetric border, and warns against replacing the largest Smith slot by aggregate valuation. Here it is the actual symmetric restriction on the common projected space.
- [October aliquot 66/5/15 typed atlas](https://github.com/eliottcassidy2000/math/blob/f8e51ec2f132ba68b1ad408835424770b0b16140/05-knowledge/results/aliquot_66_five_fifteen_20261028/ATLAS.md) preserves marked matching/lagrangian correspondences and separates numerical hits from actual maps. Our intersection projects to the named W∩S rather than a count of equally sized choices.
- [Binary gain second orbits see order-four flag](https://github.com/eliottcassidy2000/math/blob/f8e51ec2f132ba68b1ad408835424770b0b16140/05-knowledge/results/riemann_binary_gain_second_orbits_order_four_flag_20261211.md) shows why the next integral flag is necessary even after equal first counts. Here the full rank census determines the next balanced kernel and its literal continuation multiplicity.

Everything relies on the existing rational subgroup and integral paired-type hypotheses. The remaining arithmetic question is which choices of the final geometric Lag(j) are Galois stable.
