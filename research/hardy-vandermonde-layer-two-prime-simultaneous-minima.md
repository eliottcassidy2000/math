# Vandermonde layer minima glue for two primes, but not always for three

The [Vandermonde residue-tree program](https://github.com/eliottcassidy2000/math/blob/f5621dcaf70f7032dc99a505676e250ca2d309c7/research/absolute-shtuka-vandermonde-multiple-missing-layer-tree-program.md) maximizes the convex box bill for one prime. The **minimum** has a different structure: on any fixed marked Vandermonde board and with any prescribed missing probabilities a_i summing to integer k, every individual box minimum is simultaneously attainable for **any two residue trees**. Three trees already fail at k=2 and four named coordinates.

## The exact minimum and why the two-tree construction works

For a box C put μ_C=Σ_{i∈C} a_i. The missing count X_C is integral and has this mean. For any discretely convex charge ψ_C, the lower bound is
`
(1−f_C) ψ_C(⌊μ_C⌋) + f_C ψ_C(⌈μ_C⌉),   f_C=μ_C−⌊μ_C⌋.
`
It is attained whenever X_C is one of those two neighboring integers. For the Vandermonde pair charge this is binom(⌊μ_C⌋,2)+f_C⌊μ_C⌋. Sum over boxes with their nonnegative compressed precision lengths.

Place one tree with arcs from root to leaves, place the other with arcs from leaves to root, and connect corresponding named leaves by one directed arc of capacity [0,1]. Send k units from the first root to the second. Every tree arc leading into or out of its box C has integer lower and upper bounds ⌊μ_C⌋ and ⌈μ_C⌉. The fractional flow sending a_i across named leaf i is feasible (it sends μ_C on tree arcs). An integral-capacitated network-flow polytope is the convex hull of its integer flows. Write the particular fractional flow as such a mixture, not just as one integer flow. In each component, the k unit leaf links define a missing subset; the original mixture keeps every a_i exactly and all tree arc counts are rounded as required. This realizes the optimal minimum at each prime separately and hence for every nonnegative weighting of the two prices. A single tree is obtained by giving the second side no internal restrictions. The statement is about minimization; it does not contradict incompatible primewise maxima.

## Sharp four-coordinate failure with three primes

Let k=2, a_i=1/2, and take marks (0,226,381,355). On the same named board the positive-valuation pairs at 2, 3, and 5 are respectively
`
2: 01,23      3: 02,13      5: 03,12.
`
Each displayed valuation is exactly one and all other valuations at those three primes are zero. This follows by checking the differences 226,381,355,155,129,26. Each per-prime minimum is zero. For any two reports the unused perfect matching achieves both minima as a uniform law on its two pairs. But every missing pair belongs to one of the three lists, so there is no law with all three minima. With nonnegative prime prices β_2,β_3,β_5 the minimum common total price is exactly min β_p (choose uniformly on the corresponding matching). This is the lower-price counterpart to the [round-robin primewise maximization obstruction](https://github.com/eliottcassidy2000/math/blob/f268a580e9da50726ff726e162eb00cb3ffc1564/research/absolute-shtuka-fractional-layer-prime-simplex-obstruction.md), with one fixed ordered packet throughout.

The network construction applies to any two laminar box families with the same leaf marginals. It is an ordinary classical layer model; it neither identifies the formal source's allowed common law nor proves its arithmetic height axiom.
