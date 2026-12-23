# Complete rational/integral equianharmonic Bott law: two arithmetic gates

2026-12-23. Extends the first-six-valuation [Fano/Clifford integral capacity proof](https://github.com/eliottcassidy2000/math/commit/32eb4fb82e92c1ab9a13cba020bcaaa727f324db) to ALL dimensions. Also extends the peer's odd-square gate in residue class 3. The adjacent new gate is a sum of two squares in residue class 0.

Let v=v_2(n). The maximum total number L(n) of mutually complementary rank-n planes over Q or Z with every ordered four-card cross ratio satisfying x²−x+1 is exactly

- v=0 mod4: L=2v+3 if v+1 is a sum of two integer squares; otherwise L=2v+2.
- v=1 mod4: L=2v+2.
- v=2 mod4: L=2v+1.
- v=3 mod4: L=2v+4 if 2v+3 is an integer square; otherwise L=2v+3.

At v=0 the first rule gives three (the condition on four cards is vacuous). No additional arithmetic obstruction at the integral lattice stage: the common finite T-monomial lattice from the preceding paper transfers every rational representation.

Examples v=0,...,12: 3,4,5,10,11,12,13,17,19,20,21,26,27. At v=20 the sum-of-two-squares gate fails (21=3·7), so the predicted geometric 43 drops to 42; at v=11 the odd-square gate succeeds (25), yielding 26. These are exact rank thresholds, not Fermat prime or Pollock proofs.

## 1. Compute the rational Clifford algebra in closed form

By the preceding paper the k extra marks beyond 0,I,infinity correspond exactly to the negative Clifford algebra with Gram G_k=2I+J on the generators v_i=2T_i−I. Its leading principal determinants are det G_j=2^(j−1)(j+2); rational Gram-Schmidt therefore diagonalizes the negative form with coefficients

 a_j=−2(j+2)/(j+1), j≥1.

For even k=2r the Clifford algebra is central simple of degree 2^r. A pair of orthogonal generators e_1,e_2 with squares a,b generates quaternion (a,b); multiply each later generator by e_1e_2 to get the commuting Clifford algebra with its coefficients multiplied by −ab. Repeat. In square classes the multiplier before pair i is (-1)^(i−1) times the product of the first 2i−2 coefficients, namely (-1)^(i−1)i. The two quaternion parameters for that pair are thus

 A_i=(-1)^i(2i+1),
 B_i~(-1)^i i(i+1)(2i+1).

Here ~ means equal modulo a nonzero rational square. Replace B_i by −A_i B_i using the product of the two quaternion generators. It becomes −i(i+1), the square class of 1−A_i². In Brauer-symbol notation (additive for tensor product),

 (A,1−A²) = (A,1−A)+(A,1+A) = (-1,1+A).

These identities are ordinary quaternion arithmetic: (a,1−a) splits because 1−a is a norm from Q(sqrt(a)); similarly (−a,1+a) splits. Bilinearity follows from the common-slot tensor identity (a,b)⊗(a,c) ~ (a,bc), with a split matrix factor; e.g. the product of second generators realizes the new parameter and its commuting quaternion contains a nonscalar square-one element, hence splits. Symmetry exchanges the slots. Thus the total even Clifford Brauer class is the ONE quaternion

 (-1,P_r), where P_r = product_{i=1}^r [1+(-1)^i(2i+1)] mod squares.

Pair odd/even factors. The odd i gives −2i; the even i gives 2(i+1). Every odd factor cancels as a square except the last unmatched one when r is even. Consequently

 P_r = (-1)^(r/2)(r+1), r even;
 P_r = 2(-1)^((r+1)/2), r odd

as square classes. This telescoping is the new arithmetic Bott mechanism: not a separate local calculation at every prime.

For k=2r even, the minimum rational module rank is 2^r if this quaternion splits, or 2^(r+1) if it is division, by central simple matrix algebra dimension. Every module rank is a multiple of that minimum. The quaternion (-1,P) splits iff P is a positive rational norm from Q(i). For positive integer P that is equivalent to a sum of two integer squares, or every prime 3 mod4 having even exponent (classical two-square theorem; rational denominators do not alter the criterion). Thus:

 r=0 mod4: rank 2^r iff r+1 is a sum of two squares, else 2^(r+1);
 r=1 or 2 mod4: rank 2^(r+1) (negative P);
 r=3 mod4: rank 2^r (P=2).
The empty r=0 case has rank 1.

## 2. Odd Clifford center and the second gate

For k=2r+1 the rational volume is central and squares, up to a square factor, to

 δ=(-1)^(r+1)(2r+3).

Indeed the volume-square sign is (-1)^(k(k+1)/2) times det G_k, and det G_k=2^(2r)(2r+3). Its central algebra is K=Q[s]/(s²−δ). Since the even Clifford algebra times the volume spans the odd part, the entire algebra is the even central simple algebra extended to K (if K=Q×Q, two copies).

- r=1 mod4: δ=2r+3≡5 mod8, nonsquare. The even quaternion is division at every real place since P=−2. It remains division over this real quadratic center. Minimum rational rank is 2^(r+2).
- r=3 mod4: δ positive, the even algebra is already split. Minimum rational rank is 2^r when δ is a square, or 2^(r+1) otherwise. This is the peer's odd-square condition.
- r even: δ negative, K imaginary quadratic, and the quaternion always splits over K. Here is an elementary norm proof avoiding any unverified local-global inference. Write u=r+1 and s²=−(2u+1). Then −u=((s+1)/2)²+((s−1)/2)² is a norm from K(i). If r=2 mod4, P=−u, done. If r=0 mod4, P=u; 2r+3≡3 mod8, hence the classical Legendre three-square theorem gives a,b,c∈Z with a²+b²+c²=2r+3 (all odd, so a²+b²≠0). In K,
 [(as+bc)/(a²+b²)]²+[(bs−ac)/(a²+b²)]² = −1.
 Thus −1 and −u are both norms, giving u as a norm too. The minimum rational rank is 2^(r+1) in every even-r odd-k case, including r=0.

These rank minima divide every module dimension, and exist by taking a simple module. The classification only uses quaternion splitting and the explicitly computed quadratic center; no unspecified Schur-index bound or conjecture.

## 3. Translate exactly to capacity

Even and odd minimum ranks above are powers of two, so feasibility on rank n is precisely valuation v≥the minimum exponent. Upper degree bounds already forbid k>2v+1 by central simple degree (or restriction to even k=2v+2). Test k=2v+1,2v,2v−1,2v−2 in the formulas:

- v=0 mod4: odd candidate fails; even 2v works iff v+1 passes two squares, else 2v−1 works.
- v=1 mod4: first two fail; 2v−1 works.
- v=2 mod4: first three fail; 2v−2 works.
- v=3 mod4: odd highest 2v+1 works iff 2v+3 square, else 2v works.

Add the three normalized legs. Integral existence at every permitted dimension follows from the finite ordered-monomial Z-span of the T_i applied to a rational basis, as in the earlier Fano proof; pairwise inverses and four-card equations remain integral. Every integral bank is rational after tensoring with Q, so no further integral-only increase is possible.

For v=0 mod4 the extra gate has an exact prime interpretation (v+1 has a prime 3 mod4 to odd valuation); for v=3 mod4 the gate is an actual square discriminant, not a parity read. The rational law differs from the purely binary octal capacity in both residue classes. This proves precisely when the integral uniform bank realizes each geometric capacity, not a claim about all Z_p banks or integral stabilizer surjectivity.

## 4. Three old arithmetic frames

- [Quaternion Fermat-factor height cutoff](https://github.com/eliottcassidy2000/math/blob/main/research/quaternion-dyadic-approximation-height-fermat-norm-cutoff.md): odd valuations in an inert norm extension force exact missing rungs. Here the telescoped quaternion supplies the exact Q(i) norm target v+1, instead of 2^n−1. Both are genuine prime-wise norm gates, but neither proves a Fermat prime cutoff.
- [Signed Paley cyclotomic norm fold](https://github.com/eliottcassidy2000/math/blob/main/research/paley-signed-cyclotomic-fold-integral-norm-cutoff.md): actual signed norm packets, not aggregate ranks, realize when the target is attainable. The common-slot telescoping keeps the sign P_r rather than retaining only its absolute value.
- [October signed-XOR eight-square rectangle](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session112_counting_interfaces_20261030/norms/NORM_SIGNS.md): the Fano line geometry in the rank-eight construction is precisely the first square gate k+2=9. Its affine orientation signs are a separate composition law; the present rational Clifford representation extends past the octonion norm-composition cutoff by enlarging its module, not by pretending every higher XOR algebra composes norms.
- The five-leg fixed-deck compiler supplies arbitrary joint operator data; uniform equianharmonic cards instead force this complete, special tame Clifford algebra. This is a concrete arithmetic classification of a particular glued geometry, not the announced absolute shtuka definition.
