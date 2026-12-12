# A sharp logarithmic gauge threshold for infinitely many equal gaps

Use the base-p digit model of the [equal-gap recurrence result](https://github.com/eliottcassidy2000/math/blob/1714e8af06636f59aa6b5a96a77a1106af7a3df8/05-knowledge/results/higher_orbit_heat_equal_gap_spacing_and_gaussian_maximum.md#on-one-infinite-digit-address-the-recurrence-threshold-is-five-orbits), with r≥4 equally sized nonempty marked bands and at least one neutral residue. The alphabet has p digits; the internal residue chain keeps its state with probability 1/p and otherwise refreshes uniformly on Z/(p−1). Write E for addresses that have infinitely many depths with all r counts equal and positive. Existing work gives full Hausdorff dimension despite zero probability; see [the full-dimension comparison](https://github.com/eliottcassidy2000/math/blob/b45c0fe8129ddab4124405612a0e9d70a3b82b46/05-knowledge/results/hadamard_equal_gap_digit_sets_full_dimension_20261212.md).

For the Hausdorff gauge g_γ(t)=t(log(1/t))^γ near zero, set α=(r−3)/2. Then
```
H^(g_γ)(E) = 0         when γ<α,
H^(g_γ)(E) = infinity  when γ≥α.
```
This includes the critical gauge γ=α. It is about digit addresses after mapping into [0,1], not the density of exceptional integer cutoffs.

## The two probability estimates

Set d=r−1. The difference sum in Z^d takes increments e₁,…,e_d,−1⃗, or 0 according to the refreshed or retained residue's band. These steps have mean zero, span the lattice, and include zero with positive probability. For any initial internal residue the transition is positive. Fourier tilting gives a uniform bound C(1+t)^(-d/2) on the probability of any specified difference displacement after t digits. It also gives a lower bound c t^(-d/2) at displacements x=o(√t), uniformly in the initial internal residue and such centrally scaled x. For the latter use the ordinary multivariate lattice local limit: the characteristic matrix is positive before tilting, so spectral radius one requires the phases of all steps to be equal. The zero step fixes the common phase at 1 and the e_i then force the frequency to be zero. At zero the leading eigenvalue has negative quadratic term with covariance equal to the stationary step covariance times (p+1)/(p−1) (each mean-zero internal function has lag multiplier 1/p). The covariance is positive definite. Fourier inversion away from zero is exponentially small and the rescaled integral near zero converges to the nonsingular Gaussian, uniformly for central displacements.

Take a window [N,2N] with entering time ≤N/2 and starting difference o(√N). The probability of at least one tie in the window is bounded above and below by constants times N^(-α). The expected number of ties in the window has that size by summation of the local bounds. At the first tie the future expected total number of visits to zero, including that tie, is uniformly bounded: sum C(1+t)^(-d/2), finite since d≥3. The strong Markov property therefore converts the expected count into the matching lower bound on the hit probability. The demanded positivity of the equal band counts can only exclude paths with no marked visit at all, exponentially unlikely across such a window from the starting time. For the upper bound alone the starting difference can be arbitrary, using the uniform local bound.

## Zero below the threshold

At depth L there are at most C p^L L^(-d/2) cylinders with a tie. Use all such cylinders for L≥N to cover E. Their total g_γ cost is bounded by C′ Σ_(L≥N) L^(γ−d/2), which tends to zero when γ<d/2−1=α.

## Infinite at the critical gauge

For a prefix ending at time T, choose M candidate windows [N_i,2N_i] with N_(i+1)≥4N_i and the first N₁ arbitrarily large compared with T². Use a uniform mixture of M possible block laws: select one window uniformly, then sample ordinary digit continuations from T+1 through 2N_M conditioned on a positive tie in that window, given the starting prefix. Every window is usable from every starting prefix, with probability at least cN_i^(-α) by centrality of the entering difference O(T). Every resulting block contains at least one positive tie.

For a partial prefix of length L inside this block, its likelihood ratio over ordinary continuation probability, in component i, is at most C when L≤N_i/2. Indeed the numerator, the probability of the selected window event conditional on the partial prefix, is at most C′N_i^(-α) by the uniform upper local bound, while the denominator is at least cN_i^(-α). When L>N_i/2, the trivial numerator bound 1 instead gives a ratio at most C N_i^α. Averaging over i and summing the latter bounds over geometrically increasing N_i<2L yields the uniform mixture bound
```
likelihood ratio ≤ A (1 + L^α/M).
```
Here A is independent of T, M and the chosen sufficiently large windows. This is why using a mixture of possible windows, not a fixed window or a fixed hit time, can reach the critical exponent.

Iterate in successive blocks. Let T_j=2N_M be the deterministic ending time of block j, and D_j an upper bound for the largest depth-T_j cylinder density relative to p^(-T_j). Given D_(j−1), first choose M_j so large that A D_(j−1)/M_j≤2^(−j−1). Then choose its windows far enough out that A D_(j−1)/T_j^α≤2^(−j−1), as well as satisfying the centrality condition above. It follows from the likelihood bound that D_j≤2^(−j)T_j^α. For all T_(j−1)≤L≤T_j the cylinder density divided by L^α is bounded by
```
A D_(j−1)/T_(j−1)^α + A D_(j−1)/M_j,
```
which tends to zero with j (ignore the initial block, where T₀=0). The resulting probability ν is supported on E and satisfies ν(cylinder of depth L)=o(p^(-L)L^α) uniformly over cylinders. An interval of comparable length meets boundedly many depth-L cylinders, and there are no atoms. Thus for every ε>0 all sufficiently small intervals I satisfy ν(I)≤ε g_α(|I|). Any sufficiently fine cover of E has total gauge cost at least 1/ε. Letting ε tend to zero proves infinite measure at the critical gauge, and monotonicity of gauges proves it above.

The upper bound spends all potential hit depths. The matching lower bound first groups possible hits into windows, saving a full power of log over exact-depth conditioning; it then mixes many possible window scales to absorb the conditioning cost of earlier blocks. Neither step requires deterministic ties at fixed block boundaries.

## Integral test for slowly varying refinements

More generally put g(t)=t H(log_p(1/t)) near zero. Assume H is eventually nondecreasing and grows at a controlled positive rate on multiplicative scales: for some 1<a≤b<∞,
```
a H(x) ≤ H(4x) ≤ b H(x)     for all sufficiently large x.
```
Take g to be a gauge, or replace it by a comparable monotone interpolation if needed. Then
```
H^g(E) = 0         if Σ_(L≥1) H(L) L^(-d/2) converges,
H^g(E) = infinity  if that series diverges.
```
The convergence proof is the same cylinder cover. For divergence, grouping depths into intervals [4^i,4^(i+1)) shows that Σ_i H(4^i)4^(-αi) diverges. In each block select consecutive geometric windows at such scales N_i=4^i, far enough past the entering depth for the same central lower bound. Weight the component for window i proportionally to H(N_i)N_i^(-α), with normalizing sum S. A partial prefix of depth L has at most constant contribution from the components with L≤N_i/2. The others contribute at most
```
(C/S) Σ_(N_i<2L) H(N_i) ≤ C′ H(L)/S,
```
where the first scale inequality sums the geometric series backwards and the second scale inequality compares H(2L) and H(L). Thus the analogue of the block bound is A(1+H(L)/S). The divergent tail lets us make S arbitrarily large in every block while taking the last window arbitrarily far out. Replacing M_j by S_j and T_j^α by H(T_j) in the critical-gauge induction gives uniform cylinder densities o(H(L)), proving infinite measure.

In particular g(t)=t(log(1/t))^α(log log(1/t))^β gives zero for β<−1 and infinity for β≥−1. The same test distinguishes further iterated logarithms; the exact transition is the summability of the gauge against the local return count.
