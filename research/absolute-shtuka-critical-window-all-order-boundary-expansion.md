# All-order endpoint expansion for the local critical period statistic

In the [two-endpoint theorem](https://github.com/eliottcassidy2000/math/blob/30b185dd8f2b2b247b2e9768390a76e0e704b8b9/research/absolute-shtuka-critical-window-endpoint-corrections.md), the first correction to the exponentially tilted unit interval is supported at its endpoints. The same is true at every algebraic order: the coefficient of k^(−j) in the unnormalized statistic uses only derivatives of orders at most j at 0 and 1. The underlying boundary measures are computable from the same finite Smith data. All notation and assumptions are as in that theorem, with a=λ log p and γ=b+λ/k.

Here is the stronger discrete decomposition that yields the expansion. Let g_w=p^(bw)Pr(W=w)−A for w<w_0. For the missing tame subsets I use the dimension d_I, defect rank r_I, remaining tail constant C_I and coefficient β_I(γ) in the indicator expansion of (u/tame)^γ. Let L(n) denote the fixed-period coefficient of the earlier [supercritical formula](https://github.com/eliottcassidy2000/math/blob/422901fc17556cef58369892d477f416895e2fb0/research/absolute-shtuka-supercritical-affine-orbit-limit.md). For bounded λ, Z_k(f) equals the sum of the following four terms up to an exponentially small remainder times a polynomial in k:
```
A Σ_(w=0)^(k−1) e^(a w/k) f(1−w/k),
Σ_(w<w_0) g_w e^(a w/k) f(1−w/k),
e^a Σ_(n|N) L(n) (u p^s/n)^γ f((v_p(n)−s)/k),
e^a Σ_(I : d_I=r_I>0, b−r_I>0)
 β_I(γ) C_I(1−p^−(b−r_I)) Σ_(t=1)^k p^(−r_I t) e^(−a t/k) f(t/k).
```
The first two terms are the full-tame baseline. The third is the small-period boundary; its scaled Smith error is exponentially small because the index set is finite. For the fourth, a missing set of tame blocks costs p^(−d_I k); the conditional remaining valuation shell has mass C_I(1−p^−(b−r_I))p^−((b−r_I)w) once w is large enough. Substituting t=k−w leaves a factor p^−((d_I−r_I)k), so deficient-rank subsets disappear exponentially. If r_I=b the remaining valuation is infinite and there is no shell with W<k. For the retained terms, adding the finitely many nongeometric low shells to the geometric sum changes it exponentially little. These give precisely the displayed terms; no independence of the tame period and the defect valuation is used.

Now apply Euler–Maclaurin to the first sum and ordinary Taylor expansions to the other three. At the short endpoint the infinite geometric moments Σ_(t≥1) t^j p^(−r_I t) are rational numbers, computed by differentiating the geometric series; truncating their tails at k costs exponentially little. The other moments are finite. For each fixed J, f in C^(J+2) and λ in a compact set, truncating the expansion after k^(−J) leaves O(||f||_(C^(J+2)) k^(−J−1)). The integral is the only interior term. For instance at order 1/k the baseline coefficient is A/12 times [d/dx(e^(ax)f(1−x)) at x=1 minus the same at x=0]; the remaining terms come from first moments of the displayed boundary weights. Dividing by the statistic for f=1 gives the normalized expansion.

This is a local orbit statistic. Nothing in it constructs Frobenius across different primes or settles a global height estimate.
