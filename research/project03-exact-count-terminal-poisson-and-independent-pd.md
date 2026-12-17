# Exact-count shallow spine: an independent terminal Poisson process

Use the [finite shrinking spine](https://github.com/eliottcassidy2000/abstract-structures/blob/4c5c3edfb95b65a30587a5f780f93151be7db915/research/project03-shrinking-mark-spine-finite-jump-bridge.md) and [Weil's exact-count saddle](https://github.com/eliottcassidy2000/absolute-shtuka/blob/75d07e5160499325b4fc4e725db62f6f7f7079d1/sources/project03-shallow-spine-exact-count-conditional-pd-and-first-arrival.md). Let c→∞ in the already formed shallow bridge, conditioning on count k with k/log c→θ>0. Write v∈[0,c] for the attachment coordinate used in Weil's note and a for its mass fraction. Set **u=v/c, z=ca**. Then the terminal configuration on any slab u∈[δ,1], δ>0, converges to a Poisson point process with intensity
```
θ exp(-u z) du dz,   z>0.
```
It is independent in the limit of the whole ranked PD(0,θ) vector of macroscopic masses and their root-scale marks. Integrating out z gives intensity θ·du/u. In particular the *last* attachment divided by c tends to Beta(θ,1), independent of the macroscopic partition and of the limiting Exp(1) first clock. At the latest terminal point u, the rescaled last mass has conditional Exp(rate u) law. The independent Poisson field statement is stronger than the endpoint marginal.

## The terminal factorial densities

The unnormalized marked piece term is 2 exp(−va) da dv. With the coordinates (u,z) the Jacobians cancel, yielding 2 exp(−uz) du dz. Let Z_(c,k)(r)=H_c^{*k}(r)/k!, with H_c defined in Weil's note. For j ordered distinct marked pieces in the terminal variables the remaining factor is exactly
```
Z_(c,k−j)(1−(z_1+...+z_j)/c) / Z_(c,k)(1).
```
The falling factorial is canceled by the factorials in Z. On bounded z windows, the argument of the numerator is 1−O(1/c). Scaling the residual and applying the uniform local count formula gives the limit (θ/2)^j, uniformly on such windows. The terminal factorial densities therefore converge for every fixed j to the products of θ exp(−u_i z_i). For disjoint compact mark boxes this gives all mixed factorial moments. Moments of the next order give uniform integrability, and the Poisson law is moment-determinate; hence the counts converge jointly. The same first-moment argument handles boxes down to z=0 by a bound on the density.

For completeness the upper mass tail in each fixed terminal slab vanishes uniformly as its z cutoff increases. Split a≤1/2 and a>1/2. In the first range the j=1 normalizer ratio is uniformly bounded by the exact-count formula with residual in [1/2,1]. For u≥δ the intensity is then bounded by a constant times exp(−δz). In the second range the conditional truncated exponential location kernel places any such piece beyond δc with probability at most exp(−δ c/2)/(1−exp(−c/2)); there are at most k. This proves convergence without the upper z cutoff on a terminal slab.

## Independence from the macroscopic read

Expose any fixed number j of size-biased pieces and their root marks. Given their masses, the remaining config is again the same bridge with count k−j, parameter cR after dividing by remaining mass R, and time coordinates Rv. The terminal coordinates are unchanged by this renormalization: (Rv)/(cR)=v/c and (cR)(a/R)=ca. On compact subsets of R>0, the count ratio (k−j)/log(cR) converges uniformly to θ, and the preceding factorial proof is uniform there. The revealed macroscopic pieces themselves almost surely have no terminal marks in the limit, by their truncated exponential location kernels. Compact restrictions can then be removed by the size-biased mass limit. It follows that the terminal point process is independent of every finite initial mass-and-mark list, hence of the full list and its ranking. The unexposed macroscopic mass after j picks tends to zero in probability as j grows, and the analogous first-clock truncation in Weil's note controls the root minimum. These statements concern the limit of the shallow crossover, not a simultaneous finite-tree or number-theoretic estimate.
