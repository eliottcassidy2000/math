# A sharp logarithmic gauge threshold for infinitely many equal gaps

Use the base-p digit model of the [equal-gap recurrence result](https://github.com/eliottcassidy2000/math/blob/1714e8af06636f59aa6b5a96a77a1106af7a3df8/05-knowledge/results/higher_orbit_heat_equal_gap_spacing_and_gaussian_maximum.md#on-one-infinite-digit-address-the-recurrence-threshold-is-five-orbits), with r≥4 equally sized nonempty marked bands and at least one neutral residue. The alphabet has p digits; the internal residue chain keeps its state with probability 1/p and otherwise refreshes uniformly on Z/(p−1). Write E for addresses that have infinitely many depths with all r counts equal and positive. Existing work gives full Hausdorff dimension despite zero probability; see [the full-dimension comparison](https://github.com/eliottcassidy2000/math/blob/b45c0fe8129ddab4124405612a0e9d70a3b82b46/05-knowledge/results/hadamard_equal_gap_digit_sets_full_dimension_20261212.md).

For the Hausdorff gauge g_γ(t)=t(log(1/t))^γ near zero, set α=(r−3)/2. Then
```
H^(g_γ)(E) = 0         when γ<α,
H^(g_γ)(E) = infinity  when γ>α.
```
The critical gauge γ=α is not decided here. This is about digit addresses after mapping into [0,1], not the density of exceptional integer cutoffs.

## The two probability estimates

Set d=r−1. The difference sum in Z^d takes increments e₁,…,e_d,−1⃗, or 0 according to the refreshed or retained residue's band. These steps have mean zero, span the lattice, and include zero with positive probability. For any initial internal residue the transition is positive. Fourier tilting gives a uniform bound C(1+t)^(-d/2) on the probability of any specified difference displacement after t digits. It also gives a lower bound c t^(-d/2) at displacements x=o(√t), uniformly in the initial internal residue and such centrally scaled x. For the latter use the ordinary multivariate lattice local limit: the characteristic matrix is positive before tilting, so spectral radius one requires the phases of all steps to be equal. The zero step fixes the common phase at 1 and the e_i then force the frequency to be zero. At zero the leading eigenvalue has negative quadratic term with covariance equal to the stationary step covariance times (p+1)/(p−1) (each mean-zero internal function has lag multiplier 1/p). The covariance is positive definite. Fourier inversion away from zero is exponentially small and the rescaled integral near zero converges to the nonsingular Gaussian, uniformly for central displacements.

Take a window [N,2N] with entering time ≤N/2 and starting difference o(√N). The probability of at least one tie in the window is bounded above and below by constants times N^(-α). The expected number of ties in the window has that size by summation of the local bounds. At the first tie the future expected total number of visits to zero, including that tie, is uniformly bounded: sum C(1+t)^(-d/2), finite since d≥3. The strong Markov property therefore converts the expected count into the matching lower bound on the hit probability. The demanded positivity of the equal band counts can only exclude paths with no marked visit at all, exponentially unlikely across such a window from the starting time. For the upper bound alone the starting difference can be arbitrary, using the uniform local bound.

## Zero below the threshold

At depth L there are at most C p^L L^(-d/2) cylinders with a tie. Use all such cylinders for L≥N to cover E. Their total g_γ cost is bounded by C′ Σ_(L≥N) L^(γ−d/2), which tends to zero when γ<d/2−1=α.

## Infinite above the threshold

Choose integer window scales N₁<N₂<… so rapidly growing that N_(j−1)=o(√N_j) and j+Σ_(i<j) log N_i=o(log N_j). For example factorial growth of log N_j suffices. Set N₀=0. Sample each successive digit block from times 2N_(j−1)+1 through 2N_j with the ordinary uniform law **conditioned on having a positive tie somewhere in [N_j,2N_j]**, given the prefix already sampled. Any entering difference has size O(N_(j−1)), so each conditioning event has probability at least cN_j^(-α), uniformly in the prefix. This defines a probability measure supported on E.

For a prefix of length L in block j, its mass relative to the ordinary cylinder probability p^(−L) is at most ∏_(i<j)(C N_i^α) for earlier completed blocks, times the current likelihood ratio. If L≤N_j/2, the conditional probability of a future window tie given this prefix is at most C′N_j^(-α) by the uniform upper bound (at least N_j/2 steps remain before each tested point). The current likelihood ratio is then bounded by a constant. If L≥N_j/2, bound it by C N_j^α instead. The chosen scales thus give
```
ν([prefix of length L]) ≤ C_η p^(−L) L^η    for every fixed η>α.
```
In the early regime the product only reaches scale N_(j−1)≤L, and in the late regime the log of the product is (α+o(1))log N_j with L comparable to N_j. An interval of length comparable to p^(−L) meets boundedly many depth-L cylinders; endpoint ambiguities contribute no atoms. The mass-distribution argument gives positive g_η-measure. For γ>α choose α<η<γ; the ratio g_γ/g_η tends to infinity, so the g_γ-measure is infinite.

The exponent saves one full logarithmic power versus conditioning on return at one prescribed depth. The saving comes from allowing a whole window of possible tie depths, then controlling the likelihood ratio at partial prefixes rather than only at block boundaries.
