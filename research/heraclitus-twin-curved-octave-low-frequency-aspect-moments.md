# A universal low-frequency aspect bank for the curved Chowla reduction

The [curved full-octave reduction](https://github.com/eliottcassidy2000/math/blob/de86bad4759eebcfd08c6d03a0ac9f5f29a88199/research/gauss-twin-curved-full-octave-mobius-root-reader.md) uses native quotient Möbius weights and one smoothly weighted sum over the roots of each modulus. A different sufficient input uses a small bank of **fixed polynomials of the log aspect ratio**. This is useful if a future distribution theorem gives stable moments of the aspect rather than exactly the particular cutoff. It is not weaker than having the one prescribed weighted estimate, nor does it prove cancellation.

Let T_j be the Chebyshev polynomial. For odd q=uv>1, (u,v)=1, put y=log(u/v)/log q in [−1,1] and define the universal moments
```
M_j(q;X) = sum_(uv=q,(u,v)=1) T_(2j)(y)
               sum_(X<n≤2X, n odd, u|n, v|n+2) μ(n/u) μ((n+2)/v).
```
Use y=0 for q=1. Under Dirichlet GRH, for fixed θ with 37/38<θ<1, it suffices that for **any one fixed ε>0**
```
max_(0≤j≤ceil((log X)^ε)) Σ_(q≤X^θ, q odd) |M_j(q;X)| = o(X/log² X).
```
There are no endpoints within the octave, square-divisor lifts, data-dependent windows in y, or odd moments in this criterion.

## Why a fixed log-scale transition is legitimate

Take fixed positive slack s sufficiently small that 37/38+2s<θ. In the curved source's proof, smooth the factors not merely over constant multiples of the original boundaries, but over a fixed width s in their **normalized log coordinates**. More explicitly set t=log q/log X, a=log u/log X=t(1+y)/2, b=t(1−y)/2, and c_α(z)=χ((z−α)/s), with fixed C∞ χ equal to 1 on z≤0 and 0 on z≥1. Replace the rectangular gate by c_(1/2+s)(a)c_(1/2+s)(b). Replace the two factors of the source's B by 1−c_(16+s)(14t+5a) and 1−c_(16+s)(14t+5b), and likewise the two factors of D by 1−c_(13+s)(6t+15a) and 1−c_(13+s)(6t+15b). Keep the original separate q cutoff. The widened cap differs from the original only where a complementary factor exceeds X^(1/2+s), i.e. its original divisor is in the GRH thin shore. The curved transitions differ only inside the corresponding inverse wedges, with the same fixed positive power margin. In the original divisor boxes the scaled derivatives of these weights are bounded (derivatives of the normalized logs even supply 1/log X), so the source's Abel summation still discards the differences. No choice of smoothing is made using the Liouville or Möbius signs.

Thus the surviving full-octave weight is W_t(y), a fixed even C∞ profile, uniformly smooth for bounded t. At fixed q all its two-factor cutoffs depend on this one coordinate. The precise constants may be widened inside the same power-saving regions; the following approximation argument works for any such uniformly smooth even profile.

## Exact moment argument and error charge

The periodic function z↦W_t(cos z) is even and invariant under z→z+π. Its Fourier series therefore becomes an even Chebyshev series W_t(y)=Σ_(j≥0) a_j(t)T_(2j)(y). Integration by parts gives |a_j(t)|≪_A(1+j)^(−A) for each fixed A, uniformly in t. In particular the coefficient ℓ¹ norm is O(1) and the uniform tail after J is O_A(J^(1−A)).

Across all moduli q≤X^θ the full unsigned occupancy of the root progressions is at most
```
Σ_q 2^ω(q)(X/q+1) ≪ X log² X,
```
using θ<1 and the ordinary divisor bound. Choose J=ceil((log X)^ε) and A with ε(A−1)>4. The truncation error in the signed sum is then o(X/log² X) even when estimated by this occupancy. The first J modes contribute at most their bounded coefficient ℓ¹ norm times the hypothesized maximum of the summed absolute moments. The discarded and retained terms together give the curved full-octave open input at precisely its log-squared budget, so the [original transfer](https://github.com/eliottcassidy2000/math/blob/de86bad4759eebcfd08c6d03a0ac9f5f29a88199/research/gauss-twin-curved-full-octave-mobius-root-reader.md) implies the full twin-prime asymptotic and the triangle deficit bound. This converts a family of cutoffs into a universal bank of bounded test weights; obtaining a deterministic bound on those moments is still the missing arithmetic.
