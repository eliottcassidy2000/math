# Directed port transport contracts after pricing the local configuration

A bias can force initial expansion in every positive **cut-only** metric. The [finite Perron policy](https://github.com/eliottcassidy2000/math/blob/15a572387e24c61b9e3850f04fbcdc27da74c7fa/research/tournament-fixed-gap-heterogeneous-cut-policy-perron.md) tests that restriction exactly. The full directed Ferrers hop process nevertheless has a strictly increasing eigenfunction at its true spectral gap. Price each adjacent hop by the change of this eigenfunction, retaining the configuration as well as the cut. The resulting weighted path metric has exact uniform contraction exp(−λt), with ordered pairs attaining equality at every time. Thus the obstruction is a lost register, not a failure of monotonicity of the repair process.

## Work in the same compressed path, without changing rates

Retain m sites, k particles with 0<k<m, and all rates r_j,ℓ_j strictly positive. The finite process is irreducible and reversible: choose site fugacities z_j with z_(j+1)/z_j=r_j/ℓ_j and assign a k-set weight proportional to the product of its z's. The ratio for a rightward hop is exactly r_j/ℓ_j, giving detailed balance. The directed graphical coupling keeps the order of prefix profiles. Let λ>0 be the actual spectral gap of the resulting reversible chain (no formula for it is assumed).

## A strict monotonicity witness from two adjacent discrepancies

An ordered adjacent pair of configurations differs by symbols +,− on neighboring sites: the higher prefix has the particle on the left, the lower on the right. Every other site has the same background bit in both chains. Under the common oriented clocks, the pair of disagreements can be shifted past a common bit b by two neighboring swaps. For example,
```
+,−,b  ->  +,b,−  ->  b,+,− .
```
Each swap requires only one clock orientation: a discrepancy moves right across a common 0 by a right hop in its occupied chain, or across a common 1 by a left hop in its vacant chain. The opposite direction works by reflection. Thus the pair can be shifted to the right end, the entire common background on its left rearranged by common hops, and then the pair shifted left to any target bond. This reaches **every** other ordered adjacent pair with positive probability at any given positive time by prescribing the finite sequence of clock rings and no other rings.

For any increasing nonconstant f, at least one adjacent ordered difference is strictly positive (the Ferrers cover graph is connected). The preceding controllability, combined with order preservation, proves that P_t f has *all* adjacent differences strictly positive at t>0.

## Obtain an eigenfunction without assuming a density observable

The cone of increasing functions has nonempty interior in the finite-dimensional space of functions: the sum of the prefix heights has every adjacent increment positive. Choose a function g in this cone whose orthogonal projection onto the λ-eigenspace is nonzero, which is possible since the projection's kernel is a proper subspace. Center g at stationarity. By reversibility and the finite spectral decomposition,
```
f = lim_(t→∞) exp(λt) P_t g
```
exists, is nonzero, is increasing, and is an eigenfunction of eigenvalue −λ. It is nonconstant by centering, and applying the strict monotonicity result to P_s f=exp(−λs)f shows that every adjacent increment of f is positive.

Assign an adjacent edge A≥B weight f(A)−f(B), and let d_f be the shortest-path metric of these weights. On comparable pairs any monotone Ferrers path telescopes, and any path must have length at least |f(A)−f(B)|. So comparable pairs have distance equal to that difference. Under the common-clock coupling their expected distance contracts by exactly exp(−λt). The Lipschitz statistic f gives the matching lower bound independently of coupling. For arbitrary starts concatenate along a shortest initial edge path to get the uniform upper bound with the same factor. In fact this is optimal among all metrics admitting a uniform exponential contraction: on a finite state space the slow eigenfunction is Lipschitz for every genuine metric, ruling out any larger exponent.

For symmetric rates a linear prefix eigenfunction already supplies these weights, recovering the fixed cut pricing. For a bias such as right rate two and left rate one on five sites with two particles, the [cut-price obstruction](./tournament-fixed-gap-directed-density-sharp-threshold.md) proves that these optimal eigenfunction increments **cannot** depend on cut alone. One must retain the common background. The result is local to a fixed gap and does not assert that the other clocks can realize these schedules or this stationary law.

## Archive checks

- [Cayley–Delannoy applications](https://github.com/eliottcassidy2000/math/commit/2cf09795f51c96710c76261e27400238a1c6b97b) use a short explicit spectral transfer. Here spectral projection certifies an optimal metric even when the eigenvalue is not given by a closed three-state transfer. The new state can require the full background word.
- The [asymmetric 677 return-window split](https://github.com/eliottcassidy2000/math/commit/946af243699e7a71906a5e8a76455c873535ff16) is an independent example where horizon labels must survive coarsening. In the present model the two starts can have the same active cut, but different common neighbors give different instantaneous rates. Thus keeping only the active cut is just as explicitly falsifiable.
- The [real–local power-arrow comparison](https://github.com/eliottcassidy2000/math/commit/111a13e5e72a7edc069478b08178237c2c96e25d) motivates checking which information a ratio preserves. Here multiplying every r_j and ℓ_j by the same constant preserves all fugacity ratios and the stationary law but scales the spectral gap by that constant. A balanced static register cannot supply the dynamical rate by itself.
