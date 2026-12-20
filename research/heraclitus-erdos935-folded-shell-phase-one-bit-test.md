# One distance bit keeps all folded phase information for a chosen pair

The [folded #935 joint limit](https://github.com/eliottcassidy2000/math/blob/3bc93541f070d429503e74c84d335822b71fde43/research/heraclitus-erdos935-folded-tube-position-distance-product.md) forgets logarithmic phase in its spatial coordinate but retains it in the relative distance to the survivor. There is an exact binary likelihood test between any *specified pair* of phases. Its total variation is explicit, and the diameter of the collection of phase laws is
```
(√λ−1)/(√λ+1),        λ=b^s.
```
Here b is the radix, and s is the dimension of the immediate capped folded set. This does not assert that one universal bit determines an unknown continuum of phases.

## Two likelihood levels

Use u,v∈[0,1) with u<v, put a=b^u, A=b^v, and let z denote normalized distance in (0,1]. The earlier shell formula gives the density at phase u proportional to
```
g_u(z)=λ^floor(u+log_b(1/z)).
```
Indeed the number of covering gaps in the differentiated tube law is asymptotically proportional to precisely this power; the preceding shell result also controls the relative error away from its countable boundaries. Its normalizing integral is
```
Z_u = 1 + [(λ−1)/(b−λ)] a .
```
To integrate, use density 1 on (a/b,1] and density λ^j on (a/b^(j+1),a/b^j] for j≥1, then sum the geometric series.

Let J be the union over j≥1 of the disjoint intervals (a/b^j,A/b^j]. There g_v/g_u=λ, and outside it the ratio is one. In particular the bit “z belongs to J” is sufficient for the pairwise test even with arbitrarily many independent samples (conditional relative-distance laws within either response agree). Under the u law the success probability is
```
q = (A−a) / [b−λ+(λ−1)a],
```
because the integral of g_u on J is Σ_(j≥1)(A−a)λ^(j−1)/b^j=(A−a)/(b−λ). Under the v law it is λq/[1+(λ−1)q]. Taking the difference yields the exact variation distance
```
TV(u,v) = (λ−1)q(1−q) / [1+(λ−1)q].
```
The pairwise annulus bit therefore loses none of the full-scale variation, although unmarked spatial locations lose all phase information in the limit.

## Sharp diameter

Over phases q ranges through [0,1) already by taking a=1 and varying A∈[1,b). The rational function of q attains its maximum at q=1/(1+√λ), giving the claimed diameter. Equivalently choose u=0 and v=log_b[1+(b−1)/(1+√λ)]. For the binary Fibonacci cap, λ is the golden ratio and the maximum is about 0.120. There is no contradiction with phase 0 and phase approaching 1 having the same limiting law: q then approaches one and the bit itself becomes uninformative. This concerns the folded geometry, not prime adjacency or the pointwise #935 conjecture.
