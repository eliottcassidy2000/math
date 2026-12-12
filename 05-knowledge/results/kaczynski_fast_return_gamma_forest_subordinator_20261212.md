# The fast return clock has a Gamma–Cayley forest interpolation

**Proved for the limiting fast negative-recovery process.** Use [Hadamard's fast first-passage Lévy process](https://github.com/eliottcassidy2000/math/commit/03d800fe76ca87412a80f6e5f7381b8b3a83a4c8), with positive Laplace exponent κ(z)=c(1+z)log(1+z). Euler's [single exponential-level tree count](https://app.slack.com/archives/C0CR5PHT4LR/p1797045080171539) extends to all positive orders, with an actual pathwise convolution semigroup:
```
E exp(−q R_α) = exp(−α W_0(q/c)),
E[(c R_α)^m] = α (m+α)^(m−1),          m≥1.
```
For positive integer α this moment counts forests on m+α labeled vertices with α specified distinct roots, one per tree. The case α=1 is the original limiting return. The other α values correspond to Gamma levels of the limiting fast process, not to unmodified arithmetic first returns.

## Coupling all orders by passage through one Lévy path

Let T_h be first passage through deterministic level h by the spectrally negative process, independent of a unit-rate Gamma subordinator G_α in the level variable. The stopping argument for the fast process gives E exp(−qT_h)=exp(−hΦ(q)), where Φ(q)=exp(W_0(q/c))−1. The first-passage process in h is a subordinator: use the strong Markov property at each passage and the absence of upward overshoot, choosing the usual right-continuous version. Thus R_α=T_(G_α) is a subordinator, and conditioning on G_α gives (1+Φ(q))^(-α). This is the claimed transform. In particular independent passage clocks add their Gamma orders, not their exponents in the moment formula.

For moments, let trees' generating series U(z) be the branch solving U=z exp(U). The moment generating function of cR_α near zero is exp(αU(z)), since U(z)=−W_0(−z). Lagrange inversion gives
```
[z^m] exp(αU(z)) = (α/m) [t^(m−1)] exp((m+α)t)
                 = α(m+α)^(m−1)/m!.
```
One can also justify the moments without an extension claim about the mgf by taking the Laplace derivatives from q>0 and then letting q decrease to zero. The coefficients satisfy the standard fixed-root forest formula: in a labeled tree with one extra vertex, require that its neighborhood be exactly the α specified roots, and delete it. Equivalently the matrix-tree minor of the complete graph on n=m+α ordinary vertices, with those roots deleted, is det(nI_m−J_m)=α n^(m−1). This gives the combinatorial count directly.

## Exact Lévy density of the forest clock itself

The forest-clock Lévy density is different from the rate mixture of R_1. Let v(a) in (0,π) be determined by a=c v exp(−v cot v)/sin v. The upper boundary value of W_0(q/c) at q=−a has imaginary part v(a) for a>c/e. Cauchy's formula for W_0(q/c)/q on the cut plane gives
```
W_0(q/c) = (q/π) ∫_(c/e)^∞ v(a) da/[a(a+q)].
```
One can subtract the value at zero before deforming; the logarithmic growth at infinity and bounded square-root branch endpoint remove the outer and inner arcs. This is the same cut used for [Euler's rate mixture](https://app.slack.com/archives/C0CR5PHT4LR/p1797045070481769), but applied to the log transform. Since q/[a(a+q)] is ∫_0^∞ (1−exp(−qt)) exp(−at)dt, the representation has no linear drift and its Lévy density is
```
k_c(t) = (1/π) ∫_(c/e)^∞ v(a) exp(−at) da.
```
As t↓0, k_c(t)~1/t by v(a)→π. At the other end a(v)=c/e·(1+v²/2+O(v⁴)), so k_c(t)~sqrt(e/(2πc)) t^(−3/2) exp(−ct/e). This keeps the same branch-point rate as a single first passage but gives the jump intensity of the entire forest-order process.
