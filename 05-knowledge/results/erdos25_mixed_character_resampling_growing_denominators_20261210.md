# A wider denominator range from mixed-character resampling

2026-12-10. **Restricted logarithmic-density extension.** Refines [Erdős's uniform phase estimate](erdos25_uniform_harmonic_phase_fourier_erdos_20261210.md). Its single-character-class chain loses a factor √φ(D). One can use a positive fraction of the reduced classes simultaneously, even though their character values differ, by replacing the chain with random resampling.

Let L=log log Y. Uniformly over all unions of multiples M and all nonprincipal characters χ mod D, for 1≤D≤√L,
    |Σ_(n≤Y,n in M) χ(n)/n| ≪ log Y · log(2+L)/√L.
Consequently the normalized phase comparison of the earlier note has error O(D log(2+L)/√L)+o(1), uniformly over residues. In the moving rational-origin theorem this permits
    B_j = o(√log log X_j / log(2+log log X_j))
instead of only o((log log X_j)^(1/3)). All the other hypotheses, including the subpower numerator, coprimality with the active moduli, and log-dense cutoffs, remain unchanged. This does not resolve Erdős #25.

## Resampling lemma for heterogeneous phases

Let X consist of m fair independent bits, and let G(X)=∏η_i^(X_i), with |η_i|=1 and |1−η_i|≥1 for each i. Suppose f is the difference of two nondecreasing functions of the bits, each bounded in [0,e]. Then
    |E[Gf]| ≪ log(2+m)/√(1+m).
For one nondecreasing function h, replacing bit i by an independent fair bit costs, in expected absolute change, one half the difference of its conditional means at 1 and 0. Summing over i gives 2 Cov(h,ΣX_i)=O(√m) by Cauchy–Schwarz. The same O(√m) variation bound holds for f by the triangle inequality.

Now choose t distinct coordinates uniformly and independently resample them to form X'. A telescoping sum shows E|f(X)−f(X')|≪t/√m: at each replacement the current configuration is uniform conditional on the chosen coordinate list, and the replaced coordinate averaged over lists is uniform among the m bits. On the other hand, conditional on the list, its replacement bits, and the untouched ones, f(X') is fixed. Averaging G over the original selected bits gives a factor of absolute value at most (√3/2)^t, since |(1+η_i)/2|²=1−|1−η_i|²/4. Therefore |E[Gf]|≪t/√m+(√3/2)^t. Choose t a suitably large constant times log(2+m) (cap at m and absorb small m into the constant).

## Application to the zeta law

Set s=1+1/log Y. In the independent-geometric valuation model for N distributed as n^(-s)/ζ(s), use all prime classes with |1−χ(p)|≥1 in the interval [exp(L²),Y]. These classes form a fixed positive fraction of the reduced residue classes for every nonprincipal χ: its image is a nontrivial cyclic group of roots of unity with uniform fibers, and at least half of those roots have angle between π/3 and 5π/3. By the same [Siegel–Walfisz](https://arxiv.org/abs/2004.02010) partial-summation argument as in the earlier note, summed over these classes, their reciprocal prime mass is ≫L. The error per class remains negligible after summing over D≤√L.

Expose high valuations and the fair-bit flags exactly as in the earlier note. The number m of flagged fair bits is a sum of independent indicators of mean ≫L (also O(L) by the prime harmonic bound). Conditional on the flags and the other valuations, χ(N) is a fixed factor of modulus at most one times G. The integrand f=1_(N∈M)1_(N≤Y)N^(s−1) is the difference of two bounded increasing functions: take h=1_(N∈M)min(N^(s−1),e), then f=h−h·1_(N>Y). Here M being a multiples union gives the needed monotonicity. The lemma applies. By Chebyshev the event m below half its mean has probability O(1/L); off that event log(2+m)/√(1+m)≪log(2+L)/√L. Multiplying the resulting character expectation by ζ(s)≪log Y gives the claimed bound.

The principal term, nonunit-phase reduction, and moving-origin comparison are unchanged. Summing the uniform nonprincipal estimates by character orthogonality and rescaling by D yields the stated O(D log(2+L)/√L) error. The gain is that no common complex phase is needed among the exposed bits.
