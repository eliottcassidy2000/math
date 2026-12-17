# The full boundary removes the fixed-factor ambiguity in split-prime windows

The [local-germ source argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3a087f2b9c9761d1f28473172b98922d4a2c3ca0/research/erh-split-prime-window-logarithmic-error-from-local-analyticity.md) gave O_L(1/a) in the hard interval of logarithmic coordinates [a,b]. If one also keeps the **entire** line Re(s)=1, but still uses no quantitative zero-free region, the result for each fixed finite Galois L/Q is
```
sup_(b≥a) | Σ_(split unramified p; a≤log p≤b) 1/p − (1/[L:Q]) log(b/a) | = o_L(1/a).
```
Thus the upper prime endpoint at which reciprocal mass first reaches one is exp(e^n a)(1+o_L(1)), not just within unspecified fixed multiplicative factors, n=[L:Q]. Multiplying the formal endpoint by *any* fixed factor bigger than one now puts the mass above one, eventually (and dividing puts it below). The sign at exactly exp(e^n a) does not follow. This fixed-field argument is not a uniform effective Chebotarev bound, an ERH proof, or a Lean replay.

## Boundary input

Let μ,ν be the prime and continuous measures of the local-germ proof and ρ=μ−ν. In Re(z)>0, the unramified split part is n times its rational prime log sum. All other unramified Euler terms use a power p^(-j(1+z)) with j≥2: for a Galois field a rational prime not splitting completely has common residue degree ≥2. The ramified local logs at finitely many rational primes are holomorphic near the boundary. Thus the Laplace difference of ρ extends across every point iτ if ζ_L has no zeros on Re(s)=1 away from its simple pole. Away from zero, the continuous transform also continues locally (its derivative is −exp(−z)/(nz)); at zero use the source cancellation of logarithms.

For clarity, the nonvanishing used here requires only the standard meromorphic continuation and simple pole of [Dedekind zeta](https://math.mit.edu/classes/18.785/2021fa/LectureNotes19.pdf). For σ>1, expand the Euler log with positive weights and apply 3+4 cos θ+cos(2θ)=2(1+cos θ)²≥0. This gives |ζ_L(σ)^3 ζ_L(σ+iτ)^4 ζ_L(σ+2iτ)|≥1. A zero at 1+iτ, τ≠0, would make the product tend to zero since the pole has order one, a contradiction. No uniform estimate for increasing |τ| is invoked.

## Arbitrary fixed bandwidth and the hard-edge limit

Take the same nonnegative even Schwartz kernel K as in the local-germ proof, but give it Fourier support in a fixed bounded interval and scale K_R(t)=R K(Rt), where R>0 is arbitrary and fixed at first. The boundary input lets K_R*ρ be Schwartz for **each** R. The constants in that Schwartz bound can depend on R and L. Meanwhile
```
(K_R*ν)(T) ∼ 1/(n T)
```
as T→∞ with R fixed, by the normalized kernel integral, splitting at T/2 as before. Hence for sufficiently large T (threshold depending on R,L), K_R*μ(T)≤2/(n T). Since K_R≥c R on an interval of radius c′/R, the mass of a cell of length c′/R about T is ≤C/(nRT), with absolute C independent of R,L. The same holds for ν.

Undo the smoothing of [a,b]. At each endpoint e, split the integral of the kernel tail against μ+ν at e/2 as before. Above e/2, break into cells of length c′/R, use C/(nRe), and sum the rescaled Schwartz tails. This costs at most C′/(n R e), again with C′ independent of R,L. Below e/2 the logarithmic cumulative bound and rapid decay cost o_(R,L)(1/e). The smoothed signed error contributes o_(R,L)(1/a) uniformly in b. Therefore the limsup of a times the uniform hard-window error is at most 2C′/(nR). Let R→∞ *after* taking that limsup.

Finally for any fixed real c,
```
(1/n) log((e^n a+c)/a) = 1 + c/(n e^n a) + O_(c,L)(a⁻²).
```
The little-o error gives a strict sign for c≠0. At any fixed ±c the hitting endpoint is bracketed, which proves the multiplicative 1+o(1) result. This is the fixed-field window counterpart to the [source ledger](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M77887.lean#L106-L182): analyticity on an arbitrarily long fixed segment prices an arbitrarily fine edge, not a single quantitative strip.