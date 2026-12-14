# Pair-balanced cubic strips approach the radial half cut quadratically

The [radial Gram theorem](https://github.com/eliottcassidy2000/math/blob/c22461c61174c9518153cc1d59afe21e66f95370/research/square_sum_radial_cut_gram_and_alternating_strips_20261214.md) gives deficit Θ(1/n) for equal alternating strips. An explicit **2n-strip cut** reaches deficit **O(n⁻²)**: put outer cell boundaries at (j/n)^3, then split each cell at its arithmetic midpoint, assigning the two halves opposite signs. The first prescription grades toward the singular corner; the midpoint gives each cell zero signed length.

Let F(t)=∫₀¹ f(x)e^(−tx²)dx. For a cell I the contribution lies between 0 and |I|/2 times the decrease of g_t(x)=e^(−tx²) across I. In a cubic-mesh cell, |I|≪n⁻¹x^(2/3)+n⁻³ for every x∈I. Summing the drop bounds as integrals of −g_t′ therefore gives
$$F(t)\ll n^{-1}\min(t,t^{-1/3})+n^{-3}\min(t,1).$$
The first exponent follows by using x√t as the integration variable in ∫x^(2/3)(−g_t′(x)) dx. Also |F(t)|≪t^(−1/2) for all t>0 by dropping signs. In the Gram integral ∫t^(−1/2)F(t)^2 dt use these bounds on (0,1), (1,n⁶) and (n⁶,∞). The first part is O(n⁻²). In the middle the first term is integrable even to infinity, with exponent −7/6, and the second costs O(n⁻³). The last also costs O(n⁻³). This proves the claimed deficit after normalization by the fixed kernel mass.

For an outer mesh (j/n)^α with fixed α>2 the same proof uses weight x^(1−1/α) and still gives O_α(n⁻²). At α=2 this particular estimate gives O(n⁻² log n). Thus the [quadratic optimum for distinct-color size bands](https://github.com/eliottcassidy2000/math/blob/da195e70c0cd47d4266c5c9bcb9ccfc4ce95fd7d/research/square_sum_radial_rectangular_conflict_cut_20261214.md) and the binary balanced-cut upper construction have different objectives. This is a rate construction, not a lower bound on the best deficit. The arithmetic radial edge limit is taken with M→∞ first for each fixed n.


## Cancel m moments per cell: every fixed inverse power is possible

For any fixed integer m≥1, a cut of at most (m+1)n strips attains Gram deficit O_m(n^(−2m)). Choose outer cells with endpoints (j/n)^α for any fixed α>2m. In each cell, affinely map to [−1,1] and assign the sign of the Chebyshev polynomial U_m of the second kind. This sign annihilates all polynomials of degree <m in the physical coordinate. Indeed under x=cos θ the sign is sign(sin((m+1)θ)), while sin θ times a polynomial of degree <m in cos θ is a superposition of sine frequencies 1 through m. Orthogonality follows by extending the signs oddly to [−π,π] and using their period 2π/(m+1). A cell thus has m sign changes, without requiring an optimization oracle.

Write F(t) for the signed Gaussian integral. Subtract each cell's Taylor polynomial of degree m−1 and integrate its integral remainder: the absolute contribution is at most a constant times |I|^m∫_I |g_t^(m)(x)|dx. Uniformly in the cell, |I|^m≪_m n^(−m)x^(m(1−1/α))+n^(−αm). For t≥1 use |g_t^(m)(x)|≪_m t^(m/2)exp(−t x²/2), and integrate after rescaling by √t. This gives
$$
|F(t)|\ll_m n^{-m}t^{(-1+m/\alpha)/2}+n^{-\alpha m}t^{(m-1)/2}.
$$
For 0<t≤1 the same derivative bound without decay gives |F|≪_m n^(−m)t^(m/2). As before, |F(t)|≪t^(−1/2) by dropping signs. In the Gram integral the first t≥1 term is integrable even to infinity since −3/2+m/α<−1. Use the second only up to n^(2α), where its squared integral costs O_m(n^−α); beyond that point the sign-free bound costs the same. Thus the Gram deficit is O_m(n^(−2m)). The constants are not uniform in m; the statement does not yet show exponential decay in the strip count.
