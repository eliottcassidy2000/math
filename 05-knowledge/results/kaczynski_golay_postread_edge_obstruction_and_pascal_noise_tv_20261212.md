# Two geometric cuts: the Golay postread obstruction and Pascal noise detection

2026-12-12. These sharpen the [physical Golay comparison](hadamard_crt_physical_probe_golay_perfect_sphere_obstruction_20261212.md) and the [Pascal boundary shift](hadamard_pascal_frontier_boundary_shift_central_curvature_20261212.md), respectively.

## A fixed bank after reading all bits cannot close the Golay gap

Let r phase bits be read once individually. Given that tentative word, allow a second bank of arbitrary physical subcube probes, chosen using the entire tentative word but fixed before any second-bank answers. With k lies over both stages, the second bank must have at least
```
       max_(0≤i<min(k,r)) ceil[ 2(k−i) binom(r,i)(r−i) / M_i(r) ],
```
where
```
 M_i(r) = max_(0≤a≤w≤r)
          { (w−a) binom(r−w,i−a) + a binom(r−w,i−a+1) } .
```
Binomials outside their range are zero. For the 12-bit, three-lie Golay comparison, already i=1 yields at least 15 *additional* probes; this entire two-stage class therefore needs at least 27 probes. This is not a 27-query lower bound for general adaptive protocols.

Proof: translate the tentative word to zero. The true discrepancy set X can be any face of weight ≤k, with k−|X| lies left in its second-bank transcript. For two candidates X,Y, Hamming distance between their honest second-bank responses must exceed (k−|X|)+(k−|Y|), otherwise the two allowable Hamming balls intersect. Charge every adjacent edge in the Boolean cube running from layer i to i+1. There are binom(r,i)(r−i) such edges and each needs at least 2(k−i) separating probes. A subcube probe fixes w coordinates and requires a of them to be ones. An adjacent edge flips one coordinate from zero to one. It exits the queried subcube only by adding one of the w−a required-zero coordinates to a lower endpoint already containing all a required ones. It enters only by adding one of the a required-one coordinates to a lower endpoint containing the other a−1. Those two edge counts give M_i(r). Summing gives the lower bound, allowing repetitions and mixed literals.

For i=1 the cases a=0,1,2 give w(r−w), r−1, 2, respectively, and higher a gives zero. Thus M₁(r)=floor(r²/4) for r≥3 (and M₁(2)=2). At r=12 the 132 edges each need four separations; one probe cuts at most 36. Moreover, **if** a 15-query second bank exists, all its probes must be pure agreement probes relative to the tentative word: just one mixed-literal probe could cut at most 11 instead of 36, and 14·36+11=515<528. Thus the only remaining 27-query two-stage construction problem uses ordinary OR masks, despite initially allowing all mixed literals. A length-15 simplex-code experiment does not solve it: its coordinate OR signatures see only linear span and can identify distinct pairs in a dependent triple. Any selection of 12 of the 15 nonzero forms in F₂⁴ contains a dependent triple: a sum-free subset has size at most 8, since it is disjoint from its translate by any one of its elements.

The result also applies to any *nonadaptive* first bank of r queries that can already determine the bits with no errors. Each of its response bits must be balanced on the full cube (injectivity makes the r-bit map a bijection), and the only balanced subcube queries are literal singletons. Their coordinates must be distinct.

## A single threshold is asymptotically as good as the whole Pascal distribution for noise parity

In [Euler's noise-parity decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1797052173899319), the normalized Pascal frontier is a CDF of S_n+L, where S_n is a sum of n independent uniform dice on 0,...,Δ−1. Write its boundary law as L=(1−θ)E+θU in the mixture sense, with E the even-budget boundary law and U uniform on 1,...,Δ−1. Put σ²=(Δ²−1)/12 and g=E[U]−E[E]; g>0 for Δ≥3. For any θ₁,θ₂, the total variation distance of the two complete laws is
```
 |θ₁−θ₂| g / (σ sqrt(2πn)) · (1+o(1)).
```
The absolute difference at any threshold within O(1) of the dice mean has the same leading constant. Thus observing one centered rank captures all leading distributional separation, even if the mixture weights depend on n. For Δ=2 the laws agree identically.

Proof: E is stochastically at most U (the capped height-one CDF for E rises faster); couple E≤U. The dice-sum mass p_n is unimodal: centered uniform lattice kernels are symmetric and unimodal, and convolution preserves that property, e.g. expand each symmetric unimodal sequence as a positive combination of centered interval indicators. Thus the total variation of p_n and its shift by one is exactly max p_n (the sum of absolute successive differences telescopes on the increasing and decreasing sides), and a shift by d has TV at most d max p_n. Averaging over the coupling gives an upper bound g max p_n. At any centered threshold, the difference of CDFs for the two shifts is the sum of U−E point masses within a bounded window of the mean. Each has the same leading value 1/(σ sqrt(2πn)) by the lattice local normal approximation from the [tilted-prefactor note](kaczynski_pascal_frontier_sharp_tilted_prefactors_20261212.md). This gives the matching lower bound from one event. Finally the difference of two θ-mixtures is exactly θ₁−θ₂ times the endpoint-law difference.

## Archive draws

- [Genuine-wide two-cluster maximizer](https://github.com/eliottcassidy2000/math/commit/9ac9010ef97c51c938007535d46465fef001ad97): isolate the exceptional probe type; here even one mixed literal makes the critical edge budget fail.
- [Cauchy-panel parity certificate](https://github.com/eliottcassidy2000/math/commit/d83595ad3d29bbc49b593953d30110fede8bc9df): change the local frame before enforcing a common budget; align the tentative word with the cube origin.
- [Greedy tetrahedral remainder law](https://github.com/eliottcassidy2000/math/commit/cdaaaa8f1d9356d601c64bd8d2321ae1cd05c027): distinguish convergence of a single statistic from total variation and look for a matching threshold.
