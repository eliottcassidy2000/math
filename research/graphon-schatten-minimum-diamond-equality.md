# The fractional Schatten minimum of a tournament graphon

**Proved.** Let (K) be a measurable skew kernel on an atomless probability space, taking values ±1 almost everywhere, and set (E_p(K)=sum_j sigma_j(K)^p) over all singular values with multiplicity. For every (1<p<2),
```
E_p(K) ≥ 2 (2/π)^p (1−2^(−p)) ζ(p).
```
Equality (for any one such p) means that (K) is a sign-switch of a pullback of the linear-order kernel. If (K) is regular, meaning (K1=0), equality means it is a measure-preserving pullback of the balanced carousel kernel. These are statements for pure tournament graphons, not for the fractional kernel (K=0). If (delta) denotes the probability that four sampled vertices induce a diamond (a directed triangle with a common source or sink), the difference from the displayed minimum is at least
```
[2 sin(πp/2) (1−2^(−p)) / (π(3 cosh 2 + 1))] δ.
```

## 1. Determinant and fractional energy

Use the regularized determinant (D_K(t)=det_2(I+tK)). Real skew Hilbert–Schmidt kernels have rotation-plane singular pairs ((a,a)) and (D_K(t)=prod_{mathrm{pairs}}(1+t²a²)). Its Fredholm coefficients are the integrals of the sampled principal determinants divided by the dimension factorial, with the sampled diagonals set to zero. One elementary justification is to expand the determinant in permutation cycles near zero: fixed points vanish, and the integral of an (r)-cycle is (operatorname{tr} K^r) for (r≥2), matching the regularized logarithm. The coefficient series is entire by the bound (k^{k/2}/k!) on its (k)-th coefficient, so the identity extends everywhere.

An even sampled determinant is an odd Pfaffian squared, at least 1. Odd determinants vanish and a four-vertex determinant is 9 on diamonds, 1 otherwise. Hence
```
D_K(t) ≥ cosh t + (δ/3) t^4   (t≥0).
```
The linear-order kernel has every even sampled determinant 1 and hence exactly (D(t)=cosh t); its singular values are two copies of (2/((2j−1)π)) by the cosine product. Using the beta integral of (log(1+t²a²)t^{-p-1}) and Tonelli gives
```
E_p(K) = (2p sin(πp/2)/π) integral_0^infinity log D_K(t) t^(−p−1) dt .
```
This holds even if the left side is infinite. The determinant comparison proves the minimum. For (1≤t≤2), the log difference is at least (log(1+delta/(3cosh 2))≥delta/(3cosh 2+1)); integration on this interval gives the displayed gap. The same determinant comparison at p=1 forces infinite trace norm.

This builds on the finite diamond/Pfaffian mechanism in [Ramanujan’s dictionary](https://github.com/eliottcassidy2000/math/blob/5133e40a699e3469b5e2307f880969b7f8108269/05-knowledge/results/tournament_dictionary_diamond_weak_cycle_extremizer_20261211.md) and the separately recorded finite switching characterization in [On determinants of tournaments and the characterization of D5](https://www.sciencedirect.com/science/article/pii/S0012365X25003747). The fractional graphon statement follows from the determinant integral rather than a comparison of Hamilton counts.

## 2. Equality and the degree-balance constraint

If equality holds, (delta=0). By Fubini choose a pivot (z) with almost every quadruple through (z) diamond-free and set (epsilon(x)=K(z,x)). In the switched kernel (K'(x,y)=epsilon(x)K(x,y)epsilon(y)), the pivot is a source. A directed triangle in (K') would give a diamond with the pivot; the four-point determinant was unchanged by switching. Thus (K') has no directed triangles almost everywhere.

For the outdegree (d(x)=Pr_y[K'(x,y)=1]), the (k)-th moment is (1/(k+1)): almost every sample on (k+1) vertices is transitive, so a named vertex is its source with exactly that probability. Hence (d(x)) is uniform on [0,1]. If (x	o y), then the out-neighborhood of (y) is contained in that of (x) up to measure zero, by triangle-freeness and Fubini; thus (d(x)≥d(y)). Independent uniform degrees do not tie. Consequently (u(x)=1-d(x)) is uniform and
```
K(x,y)=ε(x)ε(y) sign(u(y)−u(x))    a.e.
```
Conversely this representation is unitarily equivalent, on its nonzero operator part, to the linear-order kernel: multiplication by (epsilon) is unitary, and a measure-preserving pullback only adds zero modes.

For regular (K), let (f(u)=E[epsilonmid u]). The zero row integral reduces to (int_0^1 f(v)dv-2int_0^u f(v)dv=0) for almost every uniform (u), hence for all (u) by continuity. Therefore (f=0) almost everywhere: the switch sign is fair conditional on the order coordinate. The coordinate (	heta=(u+1_{{epsilon=-1}})/2) is uniform on the circle, and the displayed kernel equals +1 exactly when ((	heta(y)-	heta(x))mod 1in(0,1/2)). This is the balanced carousel pullback. The converse is immediate from the sign-switch representation with uniform independent order and sign.

## Other archive lenses

* [The odd necklace move graph](https://github.com/eliottcassidy2000/math/blob/5133e40a699e3469b5e2307f880969b7f8108269/05-knowledge/results/hardy_a000568_local_order_necklace_moves_20261211.md) keeps a finite choice of circular cut; the uniform order coordinate gives the limiting analogue without choosing an atom.
* [The A000568 frontier](https://github.com/eliottcassidy2000/math/blob/5133e40a699e3469b5e2307f880969b7f8108269/05-knowledge/results/hardy_a000568_verified_frontier_20261211.md) distinguishes the marked switching data from its unmarked zero-diamond fiber; here balance forces the conditional sign law, not a finite label assignment.
