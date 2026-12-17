# The capped inverse-square mesh on an exponentially growing interval

The [exact cap-peeling rule](https://github.com/eliottcassidy2000/math/blob/45528abad6a4102051deb4453a77f6c9a9d4bbb0/research/artin-bin-adaptive-endpoint-tax-and-exact-log-grid.md) gives a new growing-horizon regime. With R cells, take U=u+X=u exp(ρR), ρ>0, and bound each physical width by H=γU/R. For γ>1, a fraction **1/γ** of the cells are pinned at the cap, the free cells have a larger limiting log increment, and the minimum has a **negative logarithmic correction and a bounded rounding term**. These differ from the fixed-interval powers of R.

Work with cost normalized by the inverse-square prefactor D u². Put κ=1−1/γ, σ=ρ/κ, and φ(t)=(exp(t)−1)². Let m_R be the count peeled by the exact rule and put d_R=R/γ−m_R. Then
```
min E/(D u²) = κR φ(σ) − φ′(σ) log R + B(d_R) + O((log R)²/R),
B(d)=d(φ(σ)−σφ′(σ)) + φ′(σ) log(γ d) + Σ_(j≥0)(d+j)^(−2).
```
Here d_R lies on the shifted integer lattice R/γ−Z and stays in a bounded strip near [D₀−1,D₀], where D₀=1/(1−exp(−σ))>1. More precisely, it is the largest point of that lattice not exceeding D₀+O(log R/R), with the finite acceptance criterion given below. The leading cost ratio to the **uncapped** optimum is κφ(σ)/φ(ρ)>1 by strict convexity. This is not a perturbative cap on a fixed interval.

## Derivation

After peeling m cells with d=R/γ−m, the free grid ends at U−mH=H d and has n=κR+d cells. Its log increment is
`r_R(d) = (ρR−log R+log(γd))/(κR+d)`.
The last free width is H d(1−exp(−r_R(d))). It is feasible exactly when
`d(1−exp(−r_R(d)))≤1`.
For d of bounded positive size, r_R(d)=σ+O(log R/R) and the left side is strictly increasing near D₀ for large R. The peel loop cannot stop first at an unbounded d: for d≥1 and m≥0, r_R(d)≥ρ−O(log R/R) while d would make the left side unbounded. It certainly stops at the first lattice value below 1 (or earlier) for sufficiently large R. Thus the first passing lattice value is the largest at the stated threshold, with a fixed positive lower bound because D₀>1.

The normalized cost of its free grid is nφ(r_R(d)). Taylor expand around σ, using exactly
`n(r_R(d)−σ)=−log R+log(γd)−σd`.
The pinned cells contribute Σ_(0≤j<m)(d+j)^(-2). Replacing this by its infinite positive sum costs O(1/R). This gives the claimed expansion.

To remove the implicit d_R from the bounded term, take instead d_* equal to the largest point of R/γ−Z at most D₀. When the two cutoffs choose different integers, one point lies near D₀ and the other near D₀−1. Their limiting constants agree: B(D₀)=B(D₀−1), since log(D₀/(D₀−1))=σ and the difference of the tail sums is −1/(D₀−1)²=−φ(σ). Hence B(d_*) is valid in the same error term. The oscillation is real: B is nonconstant on the interval by real analyticity and its positive d⁻² pole as d→0, which no other term cancels. Consequently a dense set of fractional parts of R/γ yields more than one bounded correction; irrational 1/γ suffices.

## Limiting rounding law and mean

Put A=D₀−1. If 1/γ is irrational, the centered optimum (subtracting the linear and logarithmic terms) has limiting distribution **B(V)** for V uniform on [A,A+1]. This follows from equidistribution of the fractional parts of R/γ and the matching values B(A)=B(A+1). For rational 1/γ, the limiting empirical law is the corresponding finite orbit average. In the irrational case the mean has an elementary formula despite the infinite series in B:
```
(φ−σφ′)(A+1/2)
 + φ′[log γ + (A+1)log(A+1)−A log A−1] + 1/A,
```
where φ and φ′ are evaluated at σ. Indeed the integral of the tail sum over an interval of length one is telescoping: Σ[(A+j)⁻¹−(A+j+1)⁻¹]=1/A. This gives the companion to the [fixed-wall rounding law](https://github.com/eliottcassidy2000/math/blob/68af9a43519dd89dfba6f79414a26fb109921ed4/research/hardy-artin-mandatory-wall-rounding-limiting-law.md), but now the normalized residual is bounded at order one after removal of a logarithmic term.

## The feasibility transition at γ=1

For γ<1 the total length budget eventually fails. For γ=1 there is slack only u in the physical budget, and the last R−1 cells are capped for large R. Indeed with n≥2 remaining, the free endpoint is nH and the last free cell fits iff (1−1/n)^n ≤ u/(nH), which eventually fails uniformly. One free cell remains, so the exact normalized cost is
`(H/u−1)² + Σ_(1≤j<R)1/j²`.
This grows like exp(2ρR)/R², rather than linearly in R.

These formulas price only the positive inverse-square component of the [original finite-bin envelope](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M53280.lean#L155-L179). They do not provide a nonuniform replacement for its common integer-part comparison. The rounding seam is consistent with, but different from, the [fixed-wall strip rounding](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e5636bbd08ab6e3c3c6c0d23c54ae9025f9caa12/sources/fermat-artin-adaptive-third-order-and-integer-wall.md): here caps use up a macroscopic fraction of all cells, so the leading term already changes.
