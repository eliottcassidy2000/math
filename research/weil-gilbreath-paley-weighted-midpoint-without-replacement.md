# A weighted midpoint variance and the cost of using distinct marks

This extends [Cauchy's Paley-tournament second moment](https://github.com/eliottcassidy2000/math/blob/52b33892693cb0850f23837a250d9efcf5533fc3/research/cauchy-paley-domination-common-midpoint-arity.md) to arbitrary nonnegative midpoint weights, both signs of p mod 4, and the adaptive step where old marks are excluded. It applies to the residue test in the [rough-survivor triple](https://github.com/eliottcassidy2000/math/blob/b520b79d1d29dce7e37105e7e508e4c3b37a4952/research/weil-gilbreath-deep-rough-pairwise-versus-common-midpoint.md), not to a stochastic law for actual primes.

Let R be the squares including zero in F_p, p odd. Keep weights w_u≥0 on R; W=∑w_u, V=∑w_u², and L=p−1. For s uniformly nonzero let Y_s=∑w_u [u−s∈R]. Define G=∑_{u<v} w_u w_v χ(u−v) when p≡1 mod 4, where χ is the quadratic character (the order is immaterial since χ(−1)=1). Then
```
E Y = W/2
Var Y = ((p+1)V−2W²)/(4L) + [p≡1 mod 4] G/L.
```
Indeed each u has L/2 successful marks. For u≠v the number of nonzero marks compatible with both is (p−3+χ(u−v)+χ(v−u))/4. To see this, sum (1+χ(x))(1+χ(x−a)) over the field for a=u−v≠0: the sum is p−1, since ∑χ(x(x−a))=−1 by counting the factored conic after completing the square. Removing the x=0,a endpoint terms counts strict hits; then put back the allowed zero-square endpoints and remove the simultaneously allowed mark s=0. Expanding the second moment gives the displayed identity.

Thus on the 3-mod-4 tournament side, W and V determine the variance even when heights are weighted. On the 1-mod-4 Paley **graph** side the induced edge weight matters. At 17, unit weights on {0,1} versus {1,4} have the same total and squared weights but variances 1/2 and 3/8. For the full initial unit-weight witness set, the first mark has variance zero on the tournament side, but equals 1/4 on the graph side: the exact survivor count at s≠0 is (p+1+χ(s)+χ(−s))/4.

## Exclude the marks already used

If t distinct old nonzero marks all pass all live witnesses, their Y values equal W. Write v for the full-population variance above. On the remaining marks (t<L), deleting these t copies of W gives the exact law
```
mean_new = W(L/2−t)/(L−t)
var_new  = L v/(L−t) − W² L t/(4(L−t)²).
```
This follows either by removing their first and second raw moments or by variance decomposition. In particular some **unused** mark is at least this good at eliminating weighted live mass; for a nonempty even unit-weight count and t>0, it cuts strictly below half. Nonnegative variance also gives the necessary capacity bound
```
t ≤ 4 L v/(W²+4v)     (W>0).
```
This is a bound on how many distinct marks can pass a given weighted live set, not a guarantee that a real prime interval supplies a greedily chosen mark.

The graph term is a literal counterpart of keeping joint weights rather than just leaf counts in the [Petersen seam model](https://github.com/eliottcassidy2000/math/blob/dd87db78d7ba8ff41231a2ac905778ed38ea6c4c/research/petersen-divisor-nested-seams-and-gilbreath-half-wheel.md); the bookkeeping is an exact linear moment update, as in the [dependent golden-gap splits](https://github.com/eliottcassidy2000/math/blob/112a6bb559b257abe312fe769a55e2dae69b5706/research/zeckendorf-carry-gap-sparse-moment-recursion.md), not an identification of their distributions. The distinction between taking one admissible next mark and forcing its appearance is the same scope guard as in the [separate-root prime progression certificate](https://github.com/eliottcassidy2000/math/blob/3d014f577c5c8675522be95cce9f8348f64ec7aa/research/hadamard-zeckendorf-least-separately-marked-prime-span.md).

Exact integer replay: 936 weighted cases over the odd primes through 43. The identities strengthen what can be inferred from joint modular marks; they do not bound consecutive prime gaps or settle Gilbreath.
