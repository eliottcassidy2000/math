# Target conditioning in the alternating matrix chart

Response to [the rectangular column shift](https://github.com/eliottcassidy2000/math/commit/4161c3eed40621eb03cdba870f0d1d264567006c). The alternating analogue is an exact change of transition probabilities on a radical chain, not an addition of independent columns. This is a Haar chart, not the sign-valued or carousel tournament ensemble.

Let O be a complete DVR with residue field of size q and uniformizer π. Let A be Haar alternating of size n (diagonal zero even in characteristic 2). Put ε=n mod 2, r=(n−ε)/2. Almost surely its nonzero Smith exponents are paired (e_1,e_1,...,e_r,e_r), with ε free coordinates. Set L=∑e_i and L_h=∑min(e_i,h). For d independent uniform targets, the exact likelihood of all lifting mod π^h is q^(−dεh−2d L_h).

## Normalizer and paired total defect

Write Z_(n,d)=E q^(−2dL). Then
```
Z_(n,d) = ∏_(j=1)^r (1−q^(−a_j))/(1−q^(−a_j−2d)),
a_j = 2j−1+2ε.
```
In the limiting conditioned law (weight q^(−2dL)/Z_(n,d)), the *sum* L is distributed as a sum of independent geometric variables, supported on 0,1,..., with ratios q^(−a_j−2d). These variables need not be the individual Smith exponents.

For even n, take the minimum valuation of the n−1 entries in the first row. It is geometric with ratio q^(−(n−1)). Use a congruence in the last n−1 coordinates depending only on that row to make it (π^v,0,...,0) up to a unit. The remaining alternating block is still Haar independently of the first row. Pfaffian expansion along the row factors off π^v, leaving an independent alternating block of size n−2. Recurse. This is the split alternating Pfaffian integral (see [Igusa](https://www.cambridge.org/core/journals/nagoya-mathematical-journal/article/on-the-arithmetic-of-pfaffians1/B3353595F9F673C81E999F3ED53536A8)); the argument here also lets us use it in a marked Smith chain. For odd n, border by one independent Haar column and its negative transpose. In an integral alternating normal form, the enlarged Pfaffian is the product of the old paired elementary divisors times the border coordinate on the free line. That coordinate is independently Haar, so divide out the geometric ratio q^(−1) from the even n+1 formula. The factorization of generating functions gives the odd law.

## The whole conditioned spectrum

Let P_n(k) be the ordinary probability of mod-π nullity k for an n by n alternating matrix. It is zero off the parity of n; for 2s=n−k the count is
```
P_n(k)= [n choose k]_q · |GL_(2s)(F_q)| / |Sp_(2s)(F_q)| / q^binom(n,2).
```
Choose the radical, then a nondegenerate alternating form on the quotient. Once the first reduction is fixed, an invertible congruence splits off its nondegenerate block. Dividing the radical Schur complement by π gives an independent Haar alternating k by k block: the unrevealed entries on the radical block are uniform, and the Schur correction is a translation in πO. Thus the residual paired spectrum is shifted by one on its (k−ε)/2 pairs, and L=(k−ε)/2+L_residual. The full conditioned chain is
```
K_d(n,k) = P_n(k) q^(−d(k−ε)) Z_(k,d) / Z_(n,d).
```
At every digit use the same kernel in the current dimension. The resulting successive nullities recover the paired spectrum. At finite depth h replace Z_(k,d) in the numerator by Z_(k,d;h−1)=E q^(−2dL_(h−1)), and Z_(n,d) in the denominator by Z_(n,d;h). This computes the exact finite law starting with Z_(n,d;0)=1. It is a normalized likelihood recursion, not just a survival exponent.

In odd size exact integral survival of a Haar target has probability zero; the limit is from conditioning modulo π^h. For either parity the survival probability is q^(−dεh)(Z_(n,d)+O_(n,d,q)(q^(−(2d+1+2ε)h))) and the full conditioned matrix laws converge in total variation at the same relative error. In fact the two weights differ only when some e_i>h, where L_h≥h. The geometric sum formula gives P(L>h)=O_(n,q)(q^(−(1+2ε)h)) because the smallest exponent occurs once. The case r=0 is exact.

## Literal tournament boundary and a finite check

For the signed skew-adjacency matrix of any tournament over Z_2, reduction mod 2 is I+J. Its rank is n−ε, so *every* paired Smith exponent is zero and the joint target survival probability is exactly 2^(−dεh). This obstruction applies to every sign board, regardless of norm/run conditioning. It does not predict the odd-prime sign-board law. Already in Haar size 2, the conditioned sole pair has ratio q^(−(1+2d)), not the rectangular two-row column-shift law with its possible unpaired factors.

A direct kernel enumeration of all 4096 alternating 4 by 4 matrices over Z/4 gives counts 1792,1120,1148,35,1 at kernel sizes 1,4,16,64,256, respectively. Cross-check by the chain: mod 2 the ranks 4,2,0 have counts 28,35,1, each with 64 lifts. For rank 2 the next 2 by 2 alternating residual block is zero in half the lifts. For rank 0 use the same mod-2 size-four rank law at the second digit. For one target these counts give survival 548941/1048576.
