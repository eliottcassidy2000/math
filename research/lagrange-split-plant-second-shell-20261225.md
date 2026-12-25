# The next split-plant shell has no logarithmic enhancement

Continue the [exact first shell](https://github.com/eliottcassidy2000/each-problem/commit/adebf35601f5525303935b643d457a8a7b19960e) for the balanced split plant. Let m be even, L=m+O(1) with L≥m, n=L+m, and set B=2m/(n)_m. The degree m+1 difference vanishes. **The degree m+2 squared Walsh norm is (1/2+o(1))B**, versus (1/2 log m+O(1))B at degree m. Moreover the entire contribution from monomials containing a complete m-cycle, beyond degree m itself, is O(B/L). These statements do not control the sum of every remaining forest shell.

## Complete cycle

On a specified full m-cycle, the complement is exactly uniform labeled L-path planting, with the coefficient of that cycle factored out. Summing over all cycle supports yields B times the squared norm of the L-path likelihood. The [path variance estimate](https://github.com/eliottcassidy2000/each-problem/commit/b2c5e87b9f1f24b45468cb094c133d041b05dcfc) makes the complementary nonconstant part O(B/L). There cannot be two full cycle supports in one monomial. A monomial can contribute only even total degree: a path run of odd edge length cancels with its reversal, and m is even.

## Forest of m+2 edges

In the [formal pole factorization](https://github.com/eliottcassidy2000/math/commit/1ed8caceaaba60edfad72443ff113ab00c6572d7) use U/ρ = 1+Σ w_i P_i(z) with P_i(z)=Σ_(a=0)^k_i z^a ρ^(k_i−a). The correction to the ideal circle factor is −m[z^m]log U. Let j be the number of even runs, b the number with two edges. Dividing the absolute placement difference by m(j−1)!, its signed value up to overall sign is
```
A_j = binom(j+1,2) − (L−2)b/(j−1) + O(j²/m),
```
with middle term zero for j=1. Indeed, the explicit marker subset in log U is either all j runs, leaving deficit two in z-degree (the binomial term), or omits one two-edge run, leaving deficit zero (the sign-reversed term times the ideal path's single-marker coefficient L−2). No other subset has enough z-degree. The line's omitted tail is zero when L≥m+2; otherwise only the full explicit marker subset can reach z-degree >L, and the top two coefficients of 1/U have absolute sum at most (j+1)j!. It cannot multiply the circle correction in this degree. This proves the uniform error displayed above.

Put K=(m+2)/2. At fixed j average over uniform positive compositions of K, the run half-lengths. Then
```
E b = j(j−1)/(K−1),
E[b(b−1)] = j(j−1)^2(j−2)/((K−1)(K−2)).
```
By ordering the marked components and dividing by 2^j j!, the exact squared mass divided by B is Σ_j D_j E[A_j²], with
```
D_j = m /(j (L)_(j+2)) · ∏_(a=0)^(j−2)(m−2a),
```
using empty product one. Indeed the number of named forest supports per ordered composition is (n)_(m+j+2)/(2^j j!) and each coefficient is the placement difference times 2^j/(n)_(m+j+2).

Divide the product by ∏_(a=0)^(j−2)(L−3−a). The individual ratio is 1+(m−L+3−a)/(L−3−a). Hence uniformly D_j≤C exp(−c j²/m)/(j m²), and for j/√m in a compact subset of (0,∞),
```
D_j ∼ exp(−j²/(2m))/(j m²).
```
The latter follows by summing the first-order logarithmic terms; the quadratic remainders and bounded shifts are O(j³/m²+j/m). The b moments show that the weighted square of the middle term is o(1): it contributes O(Σ_j exp(−c j²/m)/j ·(1/m+j²/m²)). The line-tail error likewise has vanishing weighted square. Cauchy–Schwarz removes their cross terms. The leading sum is now a dominated Riemann sum, with limit
```
(1/4) ∫₀^∞ u³ exp(−u²/2) du = 1/2.
```
The same finite composition formula at L=m gives normalized forest masses 0.57373, 0.53565, 0.51072 and 0.50341 at m=20,100,500,2000. These checks illustrate convergence only. Growing shell gaps and the total forest tail remain separate.
