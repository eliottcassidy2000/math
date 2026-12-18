# Named harmonics: a shared-clock obstruction invisible to either marginal

Follow the [multiscale positive-clock budget](integer-valued-triangle-artin-multiscale-gap-budget.md), but now the candidate frequencies are the *named* progression 0,δ,…,kδ, not a continuum band. Let X,Y≥0 have any joint distribution with X+Y≤N, and put x=δX, y=δY, u=exp(ix), v=exp(iy). Exact removal of every off-diagonal cubic term on the progression requires
```
E[u^a v^b]=0 whenever (a,b) ≠ (0,0)
and max(0,a,b)−min(0,a,b) ≤ k.
```
Indeed write the two differences relative to the third spectral point; an integer translate fits the three indices in 0,…,k exactly under that span condition. In particular the moments below are genuine mixed spectral tests, not requests for frequencies outside the progression.

* For k=1 the least shared horizon is exactly δN=2π, even allowing correlations.
* For every k≥2, **δN ≥ 2π+2 arcsin(1/16)**, even allowing correlations. In fact, if each tested moment has magnitude at most ε and δN≤2π+η with 0≤η≤π, then
  **11 ε + 16 sin(η/2) ≥ 1**.
* If inputs are required to be independent, the exact horizon for every k is **δN = 4πk/(k+1)**. In particular two harmonics give a genuine coupled optimization gap to investigate: the general correlated threshold lies between 2π+2 arcsin(1/16) and 8π/3. No improvement over the independent construction is asserted.

## The mixed certificate

Let s=x+y and S=sin x+sin y−sin s. Its factorization
```
S = 4 sin(x/2) sin(y/2) sin(s/2)
```
makes it nonnegative on the full simplex s≤2π. The three admitted unit moments imply |E S|≤3ε. In the region s≤2π+η, S is still nonnegative if one of x,y exceeds 2π (the other is then below π); otherwise its negative part is at most 4 sin(η/2).

For k=1 and exact cancellation, E S=0. If s<2π uniformly, this forces x=0 or y=0 almost surely. But then (u−1)(v−1)=0 almost surely, whereas its expectation from the three admitted moments is 1. The endpoint 2π is attained by independent uniform times x,y on {0,π}.

For k≥2 use a third factor:
```
P = (u−1)(v−1)(uv−1)
  = u²v² − u²v − uv² + u + v − 1
  = −2i exp(is) S .
```
The five nonconstant moments have indices (2,2),(2,1),(1,2),(1,0),(0,1), so |E P|≥1−5ε. On the other hand
```
|E P| ≤ 2 E|S| = 2 E S + 4 E[max(0,−S)]
      ≤ 6ε + 16 sin(η/2).
```
This proves the quantitative result. At η=0, at least one of the requested moment magnitudes is ≥1/11. Knowing that each port individually can kill its harmonics cannot protect against this obstruction.

## Independent horizon and single-port comparison

One positive phase supported on an arc of length 2α, with its first k Fourier moments all zero, must have α≥πk/(k+1). Center the arc at θ=0. For any polynomial Q in e^(iθ) of degree at most k−1, (cos θ−cos α)|Q|² is nonnegative on the arc. Its expectation is its constant coefficient, because its harmonic degree is at most k. On the k polynomial coefficients that constant coefficient is the quadratic form with −cos α on the diagonal and 1/2 on the first off-diagonals. The smallest eigenvalue is −cos(π/(k+1))−cos α: the sine eigenvectors on a path give all eigenvalues cos(jπ/(k+1))−cos α. Positivity yields the claimed lower bound. This is the elementary zero-moment special case of the [frequency-selective trigonometric moment framework of Yang and Xie](https://arxiv.org/abs/1605.02431).

The uniform measure on 0,2π/(k+1),…,2πk/(k+1) attains it. Each marginal must pass the single-port test (b=0 or a=0). For independent positive times the essential supremum of the sum is the sum of the marginal essential suprema, so the budgets add. The two uniform grids cancel *every* nonzero pair of admitted harmonics and share one addition mesh; no second physical axis is necessary to read the sum.

The [radial-band atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md) explains why this finite named spectrum is a separate regime; the [marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) are the precedent for retaining both input ports when using the same sum grid; the [lattice carry example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1dc3ac2fc93791fbd4f63742754a2d347998bfa4/sources/integer-valued-triangle-lattice-multi-carry-normal-form.md) is a different setting with the same failure of independent axis tests. The new obstruction here is an exact trigonometric polynomial identity. It is not a theorem about actual Artin spectra, cancellation at unknown zeros, or absolute shtuka descent.
