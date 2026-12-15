# A sharp power-and-reciprocal budget for a single weighted Witt read

A [coherent trace-one weight](https://github.com/eliottcassidy2000/math/blob/92cfe335fbca912ce7d0b018d2893e94868fdbbf/research/project11-witt-tower-weighted-trace-one-coherent-mark.md) keeps named old values in a growing tower. But using the same retraction *as evaluation* is stronger. This is an exact, all-precision model for when moment and reciprocal normalizations can both be retained; it does not assert that the source's quotient ratios are of this polynomial shape.

Let R⊂S be a finite unramified Witt extension of degree d≥2. Let z∈S generate the residue extension, with monic minimal polynomial f∈R[X]. Fix α in R, and denominators s₁,…,s_m with pairwise distinct residues, also distinct from the residue of α. Ask for one R-linear retraction L(x)=Tr_(S/R)(w x), Tr(w)=1, which agrees with evaluation at α on
```
1, z, …, z^r,  1/(z−s₁), …, 1/(z−s_m).
```
**Exact answer: r+m≤d−1.** This holds integrally and at every Witt precision. When it is possible, the set of weights is an affine R-module of rank d−r−m−1, and every weight is a unit. With equality the weight is unique. When it is impossible it already fails over the residue field, and adjoining more unramified digits or fields cannot help a map that still retracts to the same R and keeps these same named elements.

## Proof by separating the poles

Let Q(X)=∏(X−s_i). For r+m<d, a linear relation over the residue field among the displayed elements produces, after multiplying by Q(z), a polynomial vanishing at the residue generator of degree at most r+m. That polynomial is identically zero. Evaluating it at each s_i in the residue field forces the reciprocal coefficients to vanish, since the other factors there are units; then all polynomial coefficients vanish too. Thus the displayed inputs are linearly independent modulo p and extend to an R-basis. Assign their values arbitrarily as requested, fixing the value of 1. The unramified trace pairing is perfect and gives exactly the claimed affine family of representing weights. Trace 1 forces the representing weight to be a unit.

If r+m≥d, retain a subfamily with r′+m′=d. Then f(X)/Q′(X) is an R-linear combination of the retained polynomial powers and simple reciprocals: polynomial division and ordinary partial fractions are integral because the poles differ by units. At z this expression is zero. At α it evaluates to f(α)/Q′(α), a unit because the residue polynomial is irreducible of degree d>1. Hence evaluation of all the retained reads is impossible. The same identity persists under extension, even if the retraction is allowed to change.

## The unique full moment observer becomes a selector on a named reciprocal chart

With r=d−1 and no reciprocal marks, L_α is evaluation of the unique power-basis representative of an element. For s≠α with residue distinct from α, its value on a reciprocal is exactly
```
L_α(1/(z−s)) = [1−f(α)/f(s)]/(α−s).
```
At equality the removable limit is −f′(s)/f(s). In particular at the full moment budget it disagrees with 1/(α−s) by a unit for every such denominator. This is a genuine failure of multiplicativity, not failure of the additive retraction.

There is also a useful special observer: let R=Z_p, choose z a root of X^p−X−1 in its degree-p unramified extension, and take α,s to be **exact Teichmüller lifts of F_p**. Then f(α)=f(s)=−1 at every precision. The displayed reciprocal read is exactly zero unless α=s, when it is the unit p·s^(p−1)−1 (with its usual polynomial value at s=0). Thus the d−1 moment-preserving observer reads the named reciprocal address as an exact one-point test, not as substitution into a rational formula. This gives a precise contrast to the [weighted higher-precision residual moments](https://github.com/eliottcassidy2000/math/blob/2e9ecc354b1179392b0dfacdeb5559ae226ce71a/research/project11_shift_residual_witt_traces_exact_anchoring_and_singular_pair.md), whose observable is a different normalized ratio.
