# Fixed auxiliary degree puts a sharp scale on the profitable prime bank

The [prime-by-prime optimum](https://github.com/eliottcassidy2000/math/blob/fcff45ec0733b4a5afa7171fe1f3d8ac2d14f2f6/research/euler-bsd-weighted-jet-exact-integer-block-optimum.md) fixes the primes before allowing the auxiliary degree h to grow. At finite h, the first integral coefficient row forces a cutoff. In the separate Chapter 15 kernel model, no useful prime is larger than a constant times (rho/n)h, and this same scale achieves the full divergent coefficient. This is a numerical bound within the uniform staircase model, not an independent arithmetic transfer.

Write alpha=rho/n, 0<alpha≤1, c=49/50, and let D=q+1. At prime q and integer block length L, the two required normalized budgets are x=2rho h/L and y=nh/(10L). The finite-q credit is c rho log(q)/L; the exact q-part of the coefficient-height charge is index exponent times log(q)/(2h(h+1)), using the h+1 coefficients and the exponent normalization of the manuscript. As in the prior setup require the finite Phi-axis intercept V to satisfy D V≤h. Subtract each prime's exact charge from its credit. A bank may omit unprofitable primes.

**Cutoff.** At q=0 valuation, every Phi-page b<y must be excluded, independent of how the rest of the staircase is designed. Each such page has D coefficient directions under the degree cap. Therefore the index exponent is at least D ceil(y), and the prime's net is bounded by
```
(log q)/L * [ c rho − D n / (20(h+1)) ].
```
So primes with q+1≥20 c alpha (h+1) cannot help at *any* allowed block length. The bound uses a mandatory row, not just the asymptotic area.

**Sharp leading finite-degree budget.** If h→∞ with alpha h→∞, the best net prime-bank contribution is
```
(2401/2000) alpha log(alpha h) + O(alpha),
```
uniformly for positive integer n and 0<alpha≤1. This is the q-dependent contribution only; the fixed evaluation overhead and the global arithmetic comparison are separate.

For the upper bound, the uniform all-powers property and [Newton separation](https://github.com/eliottcassidy2000/math/blob/e16720dfdcba537920e42120232e6c4ad58dfc0e/research/bsd-actual-power-staircase-carry-loss.md) give index exponent ≥2Dxy. Indeed the open triangle below the separating line has area at least 2xy; flooring both coordinates places every point into an excluded lattice cell. Excluded Phi-pages satisfy b<V and therefore have their full D directions. Consequently each q has net at most the maximum of
```
rho log(q) [ c/L − (h/(h+1)) nD/(5L²) ],
```
even allowing real L. It is (1+1/h)(2401/2000) alpha log(q)/D. Use the compulsory-row cutoff and the elementary estimate sum_(q≤T) log(q)/(q+1)=log T+O(1). For completeness, the identity log(floor(T)!)=sum_(m≤T) Λ(m) floor(T/m), together with Chebyshev's bound sum_(m≤T) Λ(m)=O(T) from the central binomial coefficient, gives sum Λ(m)/m=log T+O(1). Removing prime powers and replacing q by q+1 each changes the sum by O(1).

For the lower bound take every prime q≤alpha h/8, let L=ceil((20/49)nD), and round the two intercepts upward to U=ceil(2x), V=ceil(2y). Then DV/h≤49/100+D/h<1 for all sufficiently large h. This admissible linear cut has index exponent D(UV+U+V−gcd(U,V))/2. The area contribution D(2x)(2y)/2 gives the same limiting parabola prime by prime. Outward rounding and boundary terms cost O(D(x+y+1)) in index exponent, hence O(log(q)/h) in height since x+y=O(h/D) and D≤h. Across the selected primes this is O(alpha), by Chebyshev. Rounding L contributes only the summable O(alpha log(q)/D³) bound from the reciprocal-square identity. Summing the leading terms gives the claimed expression, including the O(alpha) difference between the cutoff alpha h/8 and alpha h.

This supplies a joint finite-degree limit for the prime part of the ledger: the exact row at valuation zero excludes primes well above alpha h, while the aspect-ratio optimum uses a bank of precisely that scale. It does not constrain nonmonomial spaces, a different arithmetic transfer, or the choice of a single very lucky form.

## Archive bridges

* [Ferrers divisor staircase](https://github.com/eliottcassidy2000/math/commit/e78173e3e7bcbc625bf643de4c8f9dbb74a32a78): the floor-area approximation drops the first row, but here that named row decides whether a prime can be profitable at all.
* [Newton gluing losses](https://github.com/eliottcassidy2000/abstract-structures/blob/7b9b208829ac68cb5c3487cead38a498710701be/abstract-concepts/k-local-newton-gluing-loss-hierarchy.md): a coarse norm does not represent the expense in the lowest grade.
* [Prime precision-profile bank](https://github.com/eliottcassidy2000/math/blob/355dbe59a4b000f7eb5cb7a265c5efe1c2aa8298/research/bsd-paired-lift-padic-precision-cut-frontier.md): rounding support and rounding precision are priced separately.
