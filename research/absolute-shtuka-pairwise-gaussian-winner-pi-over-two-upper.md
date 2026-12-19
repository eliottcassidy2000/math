# The pairwise Gaussian winner constant is at most π/2

The [ordered-bin lower bound above 0.986](./absolute-shtuka-pairwise-gaussian-many-bin-winner-0986.md) leaves the sharp square-root constant open. A continuous family of threshold variance tests improves the upper constant from 2 to **π/2**. The argument uses the marked position of the winning column, not just the unconditional rival counts.

Apply the common Gaussian cdf and let U=u be the marked uniform score, with m rivals. Write f₀(u)=P(U wins | U=u). For a fixed threshold t, let K be the number of rivals above t. Pairwise independence gives unconditional mean μ=m(1−t) and variance m t(1−t). Each rival is also uniform conditional on U, so E(K|U)=μ almost surely. For u≤t, winning forces K=0. If q=P(K=0|U=u), conditional Cauchy–Schwarz gives E(K²|U=u)≥μ²/(1−q), so
```
Var(K|U=u) ≥ μ² q/(1−q) ≥ μ² f₀(u)/(1−f₀(u)).
```
Integrating and discarding the nonnegative variances for u>t gives
```
∫₀ᵗ f₀(u)/(1−f₀(u)) du ≤ t/[m(1−t)].
```
This controls odds, rather than just win probability, on every marked tail.

Rescale x=√m(1−u), set f(x)=f₀(1−x/√m) on (0,√m) and zero elsewhere, and g=f/(1−f). The inequality says
```
∫_y^∞ g(x) dx ≤ (1−y/√m)/y ≤ 1/y       (0<y<√m).
```
Also it holds with upper bound 1/y beyond √m. In particular g is finite almost everywhere away from zero. The relaxed continuum problem has exact maximum π/2: set g_*(x)=1/x², which saturates the tail bound. For H(z)=z/(1+z), concavity gives
```
H(g)−H(g_*) ≤ w(x)(g−g_*),   w(x)=H′(g_*)=x⁴/(1+x²)².
```
The weight w increases from zero. Hence by Tonelli,
```
∫ w g = ∫₀^∞ w′(y) [∫_y^∞ g] dy ≤ ∫₀^∞ w′(y)/y dy = ∫ w g_*.
```
The latter is finite. Thus √m times the winner quota is ∫H(g)≤∫₀^∞1/(1+x²) dx=π/2.

This is sharp for the scalar *threshold relaxation* only. A score model would additionally have to couple its count variables across thresholds and respect all two-rival joint laws. The [orthogonal count construction](./absolute-shtuka-pairwise-gaussian-many-bin-winner-0986.md) supplies a lower bound for that stronger problem; nothing here identifies the true constant or claims arithmetic gluing.
