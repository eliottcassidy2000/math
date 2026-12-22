# Mixed powerful-neighbor maxima transfer over the full moving-offset window

2026-12-22. **Theorem.** Strengthens [Hadamard's uniform moving-offset LCM transfer](https://github.com/eliottcassidy2000/math/blob/48cb583e4388336acd42a9c2753f866aa0367e2d/research/hadamard-erdos-powerful-uniform-moving-offset-lcm-transfer.md), which reaches all offsets in a smaller mixed range and its chosen high-overlap extremizers in the larger range. The missing uniformity at the larger range is not relative to each tiny correlation; it is relative to the *maximal correlation*. Paying the physical overlap height and the actual local suppression together closes that optimization.

Fix 2<=r<=s and let gamma=1-1/r-1/s, b=(r-1)/(r+1), alpha_i=1-1/r_i. The interesting mixed or non-square pair has gamma>0. Let n be uniform on integer starts [X,2X], and let A_X(d) be the ratio of the joint B_r(n)>T, B_s(n+d)>U probability to the product of the two finite-box marginal probabilities. Fix any 0<xi<b and choose a small fixed u>0 with
```
(1+gamma)u < b-xi,  T=U=X^(xi+u).
```
Then for some c>0,
```
sup_(1<=d<=X^xi) |A_X(d)-A_(r,s)(d)| = O(X^(gamma xi-c)).
max_(d<=X^xi) A_X(d) = (1+O(X^(-c'))) max_(d<=X^xi) A_(r,s)(d)
```
for some c'>0. These statements are uniform across ALL offsets in the range, not only high-overlap ones. The square/square case also follows (and its uniform relative estimate is already known).

Consequently the [mixed secondary primorial theorem](https://github.com/eliottcassidy2000/math/blob/7a473c357670471a2818dec92a0c43a62106e556/research/nemenyi-erdos-mixed-powerful-neighbor-second-maximal-order-primorial.md) now describes the actual maximal finite-integer-box ratio:
```
log max A_X(d)
 = gamma xi log X
 + (c0 H^(delta-1)/(1-delta)+o(1))
       (xi log X)^(1-delta)/log(xi log X),
delta=min(gamma,1/s),
c0=1[delta=gamma]+1[delta=1/r]+1[delta=1/s],
H=s+1[delta=gamma].
```
Moreover every actual finite-box maximizer is multiplicatively 1+O(X^(-c')) optimal for the CRT problem, so the [second-order primorial stability theorem](https://github.com/eliottcassidy2000/math/blob/ede4b7f6ab5ef8c08aa78a6dc07b4c456eefc640/research/erdos-powerful-neighbor-second-order-primorial-stability-and-square-support-freedom.md) applies to its offset support.

## 1. The overlap-height penalty is paid by the same local missing power
Use Hadamard's positive joint mass H(d)=product_p (1-1/p)^2 J_(r,s)(p,h), h=v_p(d), and physical heights D_i(d)=product_(p^h||d,h>=r) p^max(h,r_i). (Here H(d) is a local mass, not the constant exponent H in the statement.) The source uniform Haar error at thresholds T,U is relative O(d^epsilon[(D_1/T)^eta+(D_2/U)^eta]). Naively D_2<=d^(s/r), which shrinks the uniform range unnecessarily for maxima.

We claim for a sufficiently small positive eta (decrease the source eta if required) and every epsilon>0,
```
H(d) D_i(d)^eta <<_(epsilon,r,s) d^(gamma+eta+epsilon),   i=1,2.
```
For h<r, the local J is the baseline J(p,0), and D_i gets no factor. For h>=s the local J is <=C p^(gamma h) by the uniform normalized geometric sum; both D_i exponents are h. There is only one remaining finite band r<=h<s. When it is nonempty, the shared valuations up to h are bounded in total, the first-coordinate continuation at v>h has second-coordinate weight 1 and is bounded, and the second-coordinate continuation at v>=s contributes at most C p^(alpha_1 h-1). Thus
```
J <= C(1+p^(alpha_1 h-1))
  <= C p^(gamma h-kappa(s-h)),
kappa=min(1/s,gamma r/(s-r))>0.
```
Indeed gamma h-(alpha_1 h-1)=(s-h)/s, and gamma h>=gamma r/(s-r)*(s-h). The exponent surplus D_2=p^s instead of p^h consumes at most p^(eta(s-h)); choose eta<=kappa. D_1 has no surplus. If r=s there is no intermediate band and no extra restriction. Normalize each repaired prime by its baseline (bounded away from zero), multiply the bounds, and absorb C^omega(d) into d^epsilon. Baseline product converges positively. This proves the claim. The argument treats intermediate-depth suppression and the large-shift error jointly instead of bounding the two separately.

## 2. Transfer in maximal scale
Divide Hadamard's absolute joint-tail errors by the leading product of marginal Haar probabilities. The Haar correction is bounded by constant times
```
d^epsilon H(d) [(D_1/T)^eta + (D_2/U)^eta]
 << X^(gamma xi-eta u+2epsilon xi).
```
Meanwhile the finite-box TV correction to the ratio is bounded by
```
X^(-b+epsilon) T^alpha_1 U^alpha_2
 = X^(gamma xi - (b-xi)+(1+gamma)u+epsilon).
```
Both save a fixed positive power against X^(gamma xi) by selecting epsilon small. Each finite-box marginal differs relatively from its leading Haar tail by a fixed negative power of X: its single-coordinate Haar convergence comes from the pure power-carrier estimate, and TV costs X^(-b+epsilon)T^alpha_i with alpha_i(xi+u)<b. In addition H(d)<<d^(gamma+epsilon) by the claim (or local moments directly). Marginal denominators therefore preserve the same uniform absolute saving, after possibly reducing c. This proves the first estimate.

A power of a fixed prime just below X^xi gives A(d)>>X^(gamma xi) for any fixed mixed pair (the normalized factor stays bounded away from zero), and for square/square the maximum is at least a positive constant. Thus the uniform absolute saving is a relative power saving at the maximum. This proves the second estimate, and applies directly in both directions to any maximizer of either model. No need to assume beforehand that the empirical maximizing offset is high-overlap. The two-term formula and stability are imported from the separate proven CRT optimization results.

## Three archival transfers
- [Cauchy's growing signed-Frobenius bank relative sieve](https://github.com/eliottcassidy2000/math/commit/7076eb1c1ef4bfaf4392e2f1cb4f35df647f1b01): relative per-cell fidelity matters for arbitrary unions, while here the objective is maximum, allowing uniform additive fidelity at its large scale instead.
- [Pell square-offset powerful-part collisions](https://github.com/eliottcassidy2000/math/commit/b18c94c3f1251b6b464ec37edef79e82522a3f88): a shared-prime collision is determined by the exact local depth rather than the gross gcd. Our missing shared levels in r<=h<s pay the otherwise excessive one-coordinate overlap height.
- [March S322 recursive staircase root-height peeling](https://github.com/eliottcassidy2000/math/commit/ccec37f10f83a57e664b1c2067b16360631888fa): the overlap and boundary are separate physical pieces. Here the intermediate-depth band is the extra boundary charge, not a second complete shared prime power.

No pointwise Erdős bound, no prime adjacency law, and no assertion that every small-correlation offset enjoys a relative power saving at this enlarged window. The new uniform estimate is additive at the maximum's scale.
