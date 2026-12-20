# Equal phases and equal weights optimize the single-Euler-cycle tape bank

[Gauss](https://github.com/eliottcassidy2000/math/blob/3c90d05656bd9099643d0eb05b9ec190e479034f/research/gauss-gilbreath-critical-tape-curve-euler-profile.md) and [Euler](https://github.com/eliottcassidy2000/math/blob/88b727566292ecdc0430ae8d97feebdede77435b/research/euler-gilbreath-finite-tape-debruijn-mesh.md#exact-limiting-excess-of-this-mesh) independently evaluated the evenly spaced Euler phases. That curve is in fact **optimal within the single-Euler-cycle class**: neither irregular phases nor arbitrary unequal mixture weights improve it. This does not prove optimality among banks using different continuations.

Use the long-overlap regime: M possible windows, q=exp(−τ/L), K∼cM/L. All K tapes start at the same entrance, spend exactly L steps reaching their chosen phases, then run forever in the forward order of **one fixed Euler cycle**. Allow any phase multiplicities and any probability weights w_i. Discarding the first L steps changes the total overlap with uniform by o(1), uniformly in weights and phases: through L−floor(sqrt(L)) the common entrance restricts all labels to a vanishing uniform set, and the leftover early time band has total discounted mass O(L^(−1/2)).

## The sharp joint concavity

Scale the late mass per edge by M. Traverse an interpolated circle in the Euler order, so between impulse phases the scaled mass decays exponentially at rate τ/L per edge, and at phase i it jumps by
```
z_i = M q^L (1−q) w_i .
```
This is exact at the discrete edges with right-continuous jump convention. Let l_i and h_i=l_i+z_i be pre- and post-jump levels. All are positive for positive weights; zero jumps follow by continuity. Set b_i=log(h_i/l_i). Telescoping around one turn gives Σ b_i=τ M/L, regardless of placements. Also Σ z_i=M q^L(1−q).

To compare with uniform, cap the scaled density at one. An interval running from h_i down to l_(i+1) contributes (L/τ)[F(h_i)−F(l_(i+1))], where F'(u)=min(1,u)/u. Sum and relabel. The overlap is, up to the uniform discretization error O(K/M),
```
L/(τ M) Σ_i g(z_i,b_i),
g(z,b)= ∫_(h−z)^h min(1,u) du/u,   h=z/(1−exp(−b)).
```
The discretization bound follows from monotonicity between impulses: each sum-integral comparison costs at most one per interval since the integrand is capped by one. Simultaneous impulses can be ordered with zero intervening length, preserving the same telescoping formula.

The function g is jointly concave on z,b>0. If h≤1, it equals z. If l=h−z≥1, it equals b. In the remaining regime l<1<h it equals 1−h+z+log h. In that middle regime
```
g_zz = −1/z²,
g_zb = h l/z²,
g_bb = −(h+l−1) h l/z²,
det Hess(g) = h l (h−1)(1−l)/z⁴ > 0.
```
Thus the Hessian is negative definite there. At the two boundaries the gradient agrees with that of the respective linear formulas, so concavity holds throughout (for example restrict to line segments and join the monotone first derivatives).

Jensen now gives the sharp upper bound on overlap by replacing both z_i and b_i by their means. The means tend to z=e^(−τ)τ/c and b=τ/c. The equal-weight, evenly spaced phase construction makes the limiting levels identical at all starts with h=z/(1−exp(−b)), attaining the bound. Therefore Gauss and Euler's clipped-exponential curve is the optimum in this class, including among unequal weights. In the strict clipped regime the optimum in the continuous impulse problem requires all jumps and log losses equal, by strict concavity at their common pair. Equal jumps translate to equal mixture weights, and equal log losses then translate to equal spacings.

## Archive transfers

- [Free simplex radius](https://github.com/eliottcassidy2000/math/blob/e1d795fb9d17e8ce4b8a09e0ceefaae8d76b3088/research/gilbreath-weight-drop-simplex-exact-covering-radius.md): a free address can repair a blocked coordinate; here the shared Euler itinerary couples the impulses, so one instead needs a joint concavity certificate.
- [Heterogeneous deficit envelope](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md): optimizing under fixed averaged coordinates can admit mixtures unless the relevant local gain is concave. Here the full Hessian rules out that possibility in the clipped region.
- [The marked overlap transport ledger](https://github.com/eliottcassidy2000/math/blob/6da2ff61132fcdf12fc35c1e00464fe64595e815/research/gilbreath-overlap-graph-transport-balance-gap.md): one must preserve the same entrance and edge frame before comparing masses. The present sharpness is confined to one continuing Euler tour, not the unrestricted path class or actual primes.
