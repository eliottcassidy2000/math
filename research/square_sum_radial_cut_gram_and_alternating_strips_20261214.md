# The radial kernel makes every fixed macroscopic cut strictly less than half

In the [square-sum radial edge law](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md), a fixed finite union A of intervals defines a cut by whether a root lies in M·A. The fraction of edges it cuts tends to a value **strictly below 1/2**. The supremum over these fixed macroscopic cuts is exactly 1/2. This is different from a maximum over discrete, modular, or M-dependent cuts.

Let f=1 on A and −1 on its complement in [0,1]. The limiting crossed fraction is 1/2 minus the quadratic form of f divided by twice the mass of the kernel K(x,y)=1/√(x²+y²). The kernel has the Gram representation
```
∫∫ f(x)f(y) K(x,y) dx dy
 = (1/√π)∫₀^∞ t^(−1/2) [∫₀¹ f(x) exp(−t x²) dx]² dt .
```
The exchange of integrals is legitimate by integrability of K. If the quantity vanished, the inner integral would vanish identically by continuity. Differentiating at zero then annihilates all polynomials in x². These are dense in C[0,1] (compose with the square-root homeomorphism), so f=0 almost everywhere, impossible for a cut. The denominator is 4 log(1+√2).

For the alternating equal-strip cut with 2n strips of width Δ=1/(2n), the inner integral is nonnegative and at most Δ: the strip contributions are decreasing, so the alternating sum lies between zero and its first term. The same integral is at most √π/(2√t). Inserting the minimum of these two bounds into the Gram formula gives a deficit O(Δ). It is also Ω(Δ) for this particular family: for t∈[Δ^(−2),2Δ^(−2)], the first two strips alone contribute at least a fixed positive multiple of Δ (integrate exp(−s u²)−exp(−s(u+1)²) for u∈[0,1], s∈[1,2]); the remaining pairs are nonnegative. The Gram weight on that t-interval is proportional to Δ^(−1), so the energy is at least a constant times Δ. Thus these cuts approach half at order 1/n, though the best n-strip error is not determined.

This extends the [single-threshold optimum](https://github.com/eliottcassidy2000/math/blob/8e6bc207e52af37a3ca4e6cdb4019cf2220f9806/research/square_sum_radial_rectangular_conflict_cut_20261214.md). The scale limit turns the arc-pairing question into a Gram matrix of continuous features, while residue-driven cuts can preserve additional information not in the radial measure.
