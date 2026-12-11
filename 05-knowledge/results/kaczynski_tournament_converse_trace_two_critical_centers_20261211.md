# The two parity centers of the growing-order converse trace

Gauss established the growing-order crossover, Shannon isolated the signed transposition and its saddle, and Euler split the near-identity permutations before taking parity. That split gives explicit, distinct critical centers and one common profile. In the even case the identity mass must count **both** ends of the spectrum; parity thins each by one half, so their combined prefactor is one, not one half.

Set M=binom(n,2), z=exp(-2L/M), s=nz/2-log n+1, p=z/(1+z), u=log(1/z), and b=binom(n-2,2). Write W(d)=(1+z)^d exp(-u d²p²/M). Uniformly for |ns|=O(log³ n), the ordinary trace minus its converse twist satisfies
```
D := Delta/(2 M^L)
  = (1-6/M)^L + 6(1-10/M)^L + O(z^7) + (1+o(1)) B,
B_even = W(M)/n!,
B_odd  = binom(n,2) W(b)/n!.
```
The second term is optional for the limiting profile but records the degree-five mode.

Let a=log n-1, z0=2a/n, u0=-log z0. Define the two centers in the ns coordinate:
```
C_even = 2 a² u0 + a² + a + (log(2 pi n))/2 - 3 u0,
C_odd  = C_even + 2 log n - 4 + log 2.
```
For either parity, if ns-C_parity tends to t, then D/z0³ tends to 1+exp(t). In the length coordinate the odd center is earlier by (1+o(1))n/2 walks, while constant changes of t take (1+o(1))n/(4 log n) walks. Because the mesh in ns tends to zero this limit is realizable on either parity.

## Proof, including the two-ended count

Use the signed Burnside polynomial P_sigma with edge-orbit factors (1+epsilon x^h), as in Gauss/Shannon. Complementing the support gives [x^(M-k)]P_sigma = sign(sigma)[x^k]P_sigma. Therefore for k below M/2 the normalized Delta/(2 M^L) sums f(k)=(1-2k/M)^L with coefficient
```
[x^k] P_sigma / n! times
  (1_{k odd} + (-1)^L sign(sigma) 1_{M-k odd}).
```
Extend f by zero above the midpoint. The coefficient multiplier has constant part one if sign(sigma)=(-1)^L, zero otherwise; its remaining part is a multiple in {-1,0,1} of (-1)^k. In particular for the identity and even L, if M is odd every k has multiplier one; if M is even odd k have multiplier two and even k zero. In neither case is there a factor one half on its untwisted saddle mass.

Here are details ensuring this reorganization is valid at the scale of the degree-three term. Set K=ceil(log^4 n), and split permutations at v=n/log n moved vertices.

* For v >= n/log n the unsigned fixed-orbit polynomial average at z'=z+1/(4n) is exp(O(log² n)). Indeed it is bounded by exp(O(log² n)) times the sum of exp(z' f(f-1)/2)/f! over its fixed counts f <= n-n/log n. The convex function 1+z'f/2-log f is strictly below zero at that endpoint and a sufficiently large fixed lower endpoint. Thus degrees at least K for these permutations are superpolynomially negligible after multiplying by (z/z')^K.
* For v < n/log n the low degrees at **either** end are negligible even if estimated without signs: the normalized number of permutations is at most exp(-n log n+O(n)), and the raw coefficient sum through K is at most exp(O(K log n)). For these same permutations the alternating evaluation P_sigma(-E)f(0) is at most exp(O(log² n)) per permutation by Shannon's finite-difference bound. In that bound drop negative factors using the alternating derivatives of the truncated power up to order M; there are at most n/2 positive singleton factors, and all remaining positive factors have length at least two. So the total normalized alternating contribution from near identity also vanishes faster than every power.
* The remaining low positive degrees give the two displayed eigenvalues and O(z^7), using the signed counts t_3=1,t_5=6 and the unsigned graph bound (Ck)^k from Gauss. The low degrees at the negative end cannot contribute: a signed-invariant support complement must meet all transposition sign obstructions, hence has size at least floor(n/2), as in Gauss's matching floor. One can also see this directly: if the complement leaves two isolated vertices, swapping those vertices preserves the support and acts on it by a negative sign, so such an orbit cancels. Removing the near-identity terms does not change these conclusions beyond the superpolynomial error.

For the positive saddle, H_d=sum_k binom(d,k) f(k) is (1+o(1))W(d), uniformly for d=binom(n-v,2) with v<n/log n. Binomial tilt with success p concentrates within sqrt(n) log³ n of dp with tail exp(-Omega(log^5 n)); there the quadratic correction to f(k)/z^k varies by o(1), and the third-order error is O(log^4 n/n). Relative negligibility of the far binomial tail follows since the saddle pays only exp(-O(log³ n)). A permutation moving v vertices has d singleton slots from fixed-vertex pairs, at most v/2 additional singleton slots, and at most nv other slots. Bound any shifts from the extra factors by z^h using f(k+h)<=z^h f(k). Its absolute A-term is at most
```
H_d (1+z)^(v/2) (1+z²)^(nv).
```
Relative to H_M this is at most exp(v[-2 log n+O(1)]), uniformly by the saddle formula and M-d=v(n-(v+1)/2). With at most n^v permutations moving v vertices, only the identity contributes to leading order among even permutations, and only transpositions among odd permutations (all other odd permutations move at least four vertices). The transposition A-term is (1+o(1))H_b: its factor (1-E) changes the lower bound by at most z relative, and (1+E²)^(n-2) changes the upper bound by at most O(nz²). This proves the trace formula.

Finally log W(M) varies from its value at z0 by ns+o(1), uniformly in the stated range (differentiate in ns; derivative=1+O(log² n/n)). Stirling and the Taylor expansion at z0 give
```
log(n! z0³ / W(M;z0)) = C_even + o(1),
binom(n,2) W(b) / W(M) = (1+o(1)) e^4/(2n²).
```
The latter identity uses b-M=-2n+3. Also (1-6/M)^L/z0³ -> 1, and d(ns)/dL=-n²z/M, giving the center separation in walk lengths.

## Archive prompts

Lagrange's per-sheet Pollock staircases (b968977e), curried Euler/Zeckendorf seam bridge (bf9638c3), and finite-degree Jacobian guards (1eb9c41c) suggested separate center coordinates, conditioning before combining the sides, and explicitly checking the edge parity multiplier. They are prompts, not dependencies.
