# The dimension-optimal integer grid bank has sharp N log N noise amplification

For a signed filtration difference with known finite integer alphabet, shift to its support endpoint and use consecutive codes 0,...,N. In [Shannon's dimension-optimal bank](./absolute-shtuka-pair-grid-one-shift-optimal-finite-bank.md) take exactly N normalized energy reads at widths 1,...,N. Under coordinatewise read error ≤η, the direct inverse on measures of known mass has total absolute mass error **O(N log(2N) η)**. This order is sharp for this *particular bank*, even on probability vectors at sufficiently small noise. Compared with the [3N centered-kink reads](./absolute-shtuka-finite-grid-integer-kink-mobius-stability.md), it uses fewer reads and has a smaller certified upper bound. It does not assert that a different width bank cannot be better conditioned.

## Direct upper bound

With G(j)=Σ_d p_d(d−j)_+ and R(j) the normalized energy,
```
G(0)=R(N),
G(j)=1/2 Σ_(k≤N/j) μ(k)[R(kj)−R(N)]  (1≤j<N),
G(N)=G(N+1)=0,
p_j=G(j−1)−2G(j)+G(j+1)  (1≤j≤N).
```
These are Shannon's accumulated-tail identity and its finite Möbius inverse, followed by the discrete second difference. If e_j is the error in R(j), then |ΔG(0)|≤η and |ΔG(j)|≤η floor(N/j). Summing absolute errors across the second differences costs at most four times the tail-error sum. Filling p_0 from total mass multiplies the bound by at most two. Thus ||Δp||₁≤8η(1+N H_N), with H_N the Nth harmonic sum. This direct estimate does not propagate earlier reconstructed masses.

## Matching lower bound: force coherent divisor signs only on odd indices

Let λ(k)=(-1)^(Ω(k)), the completely multiplicative sign with λ(prime)=−1. Choose legal reading errors e_N=0, and for k<N set
```
e_k = η λ(k)   for odd k,
e_k = 0        for even k.
```
Then ΔG(j)=0 for every even j, including zero since e_N=0. At odd j<N, complete multiplicativity gives μ(k)λ(kj)=λ(j)μ(k)^2. Consequently
```
ΔG(j)=(η/2) λ(j) · #{k odd and squarefree : kj<N}.
```
The strict cutoff simply omits the baseline index N. For every odd j both neighbors are even, so |Δp_j|=2|ΔG(j)| with *no cancellation*. At least cM odd integers up to M are squarefree for all sufficiently large M: start with ⌈M/2⌉ odds and subtract the multiples of d² for odd d≥3; Σ_(d odd≥3) d^−2 <1/2 by elementary integral comparison. Thus for odd j≤N/8 the count is ≥c'N/j (adjust constants for bounded M). Summing the odd harmonic series proves ||Δp||₁≥c'' N log(2N) η for all sufficiently large N.

This also bounds arbitrary decoders using these same widths. At fixed N take the uniform probability vector and the two perturbations ±Δp supplied by the exact linear inverse with known mass. For sufficiently small η both perturbations preserve positivity. Their exact energy vectors differ by 2e, so the unperturbed observed vector is compatible with either. Any estimate is at least ||Δp||₁ away from one of the two possibilities. No assertion about a global arithmetic law, or about unbounded supports, is needed.

## Archive comparisons

- [Centered kink divisor read](./absolute-shtuka-finite-grid-integer-kink-mobius-stability.md) takes a second difference before inversion. Here the discrete code tail permits it afterward, and parity of the error deliberately makes one set of second differences add instead of cancel.
- [Span tags with two noisy layers](./gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md) illustrate the independent need for a common reported transcript to turn an inverse bound into a lower bound. Here the observed energies, not bit positions, are common.
- [Dyadic shift conditioning](./absolute-shtuka-shift-bank-sharp-frequency-conditioning.md) is the unbounded-support Fourier regime. This result is about a finite endpoint-shift algebraic tail, with known total mass and exact width calibration.
