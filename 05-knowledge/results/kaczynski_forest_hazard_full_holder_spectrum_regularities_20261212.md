# The forest record hazard semigroup has a regularity-dependent full spectrum

**Proved.** In [the reverse forest record hazard clock](https://github.com/eliottcassidy2000/math/commit/9088c65704b26f1c4cc79119b5d8b431510021d9), a state s∈[0,1] drifts by ds/dt=1−s and at unit-rate Poisson times is multiplied by an independent Beta(k,1) variable. Let P_u be its time-u operator, u>0. On C^(m,α)([0,1]) for integer m≥0 and 0<α<1, put r=m+α. Then the full spectrum is exactly
```
closed disk of radius exp(−(1+r)u)
    union {1}
    union {exp(−u(n+n/(k+n))): n≥1, n+n/(k+n)<1+r}.
```
The disk is the Fredholm essential spectrum. Every displayed exterior eigenvalue is algebraically simple. The same formula holds on C^m with r=m, including C([0,1]). Thus for an α-Hölder read the first nonconstant mode appears outside the disk precisely when α>1/(k+1). The raw continuous read has no exterior eigenvalue except 1, consistent with [Euler's essential-radius calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797045678106299).

## The first jump is compact at any fixed regularity

Conditioning on all future times and multipliers represents the final state as an affine map of the initial state, with slope at most 1. Therefore P_u uniformly contracts each derivative seminorm in the standard C^m or Hölder norm. This does not assume strong time continuity on the full Hölder space.

Let B be the jump average,
```
B f(s)=k s^(−k) ∫_0^s y^(k−1) f(y) dy .
```
It preserves the regularity norm by its scaled-multiplier form. On s≥c>0 it gains a derivative, since (Bf)'=k(f−Bf)/s. In the first-jump representation
```
P_u f = exp(−u) f(1−(1−s)exp(−u))
      + ∫_0^u exp(−t) [B P_(u−t) f](1−(1−s)exp(−t)) dt,
```
restrict the integral to t≥ε. Its input to B is at least 1−exp(−ε), so this part maps a bounded regularity ball into a bounded ball one derivative smoother. It is compact by the compact embedding back into the original space. The segment t<ε has operator norm O(ε), using the contraction bounds before integration. Pointwise differentiation and the uniform seminorm bounds justify these integrals without any Bochner continuity assumption. Hence the entire jump part is compact. On the full Hölder space its range lies in the little Hölder space, the closed subspace obtained by closing polynomials in that norm, since every smoother approximation takes values there.

## The no-jump disk is full, not just a radial upper bound

Write x=1−s and a=exp(−u). The no-jump term is a times the dilation C_a f(x)=f(ax). Subtracting the endpoint Taylor polynomial from C_a^N leaves operator norm O(a^(rN)) by Taylor's estimate and derivative scaling. For C^m use the remainder with bounded mth derivative, so r=m. This gives the essential spectral radius upper bound a^(1+r).

For any complex λ with 0<|λ|<a^(1+r), select a complex p with a^(1+p)=λ, so Re p>r. For every smooth periodic h of period 1, x^p h(log x/log a), extended by zero at x=0, belongs to the stated regularity class and is an eigenvector of a C_a with eigenvalue λ. This is an infinite-dimensional eigenspace. At λ=0 one can use functions supported in (a,1]. So inside the disk the operator minus λ is not Fredholm, and by closedness the boundary belongs to the same essential spectrum. Compact perturbation invariance proves the asserted disk for P_u. In the Hölder case the same eigenfunctions lie in the little space (Re p>r), so this also proves its exact essential disk.

## Nothing else can sit outside except the indicated polynomial modes

The degree-n polynomial space is invariant under the generator. Its diagonal entries are −(n+n/(k+n)) for n≥0, from (1−s)d/ds and the moments k/(k+n) of Beta(k,1). These entries are distinct. Thus the polynomial spaces give all claimed exterior eigenvalues, each with one-dimensional polynomial eigenspace.

On C^m, polynomials are dense. On the little Hölder space this is true by definition. Outside the essential disk, any additional isolated eigenvalue would have a nonzero Riesz projection. Its restriction to every finite polynomial space is zero unless the eigenvalue is a polynomial one; density rules out any other exterior value. For an exterior polynomial eigenvalue the same projections have range in one common one-dimensional space, giving algebraic simplicity. In the full Hölder space use the quotient by the little space: the jump term acts as zero there and the dilation has spectral radius at most a^(1+r), by the same finite-rank Taylor subtraction. Hence all exterior generalized eigenvectors lie in the little space. This completes the full-space spectrum and multiplicities.

The deterministic no-jump atom is visible at arbitrarily fine resolution. A more regular observable pays a factor exp(−ru) to see it, and only then can slow polynomial modes emerge beyond the essential boundary. This is a statement about observer norms, not a change in the physical record process.

## Archive draws

- [Collatz residue collision mixing](https://github.com/eliottcassidy2000/math/commit/1094fc425d296bb9df1e4e816bd700e9c0423081): a change of readout changes the limiting obstruction; here it changes the spectrum of the same transition.
- [Cyclotomic-free central residue graph](https://github.com/eliottcassidy2000/math/commit/8ba6586e575ff5ae45d7c6f56f2e87bea80a31be): quotient out the directions already explained by finite data before asking what survives. Here the endpoint Taylor jet is finite rank and the dilation remainder sets the disk.
- [Constructive-link spectrum replay](https://github.com/eliottcassidy2000/math/commit/3cb7969b5f4b25d1a4b4a5e84d33f1bb3b659081): separate the retained finite spectrum from the other mechanism. Here a dense family gives the isolated eigenvalues but cannot certify what occurs in the essential interior.
