# Below the Gaussian carry threshold, the read widths are geometric

Use the [all-precision carry ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/b638116764979e64add20f383ce564b33104e749/abstract-concepts/gilbreath-dyadic-all-precision-carry-ledger.md). Write L=s−1 for the precision cutoff at depth 2^k−1, so a fold slot with c carries is read iff c<L and then uses L−c bits. [Riemann's Gaussian window](https://github.com/eliottcassidy2000/abstract-structures/blob/98a2605118a8959dcd13443b3720a4dec79d5e75/abstract-concepts/gilbreath-dyadic-carry-budget-gaussian-threshold.md) centers L near k/2. If instead L/k→a strictly between 0 and 1/2, then the number of slots read is exponentially small relative to the whole fold cone. **Among the slots that are read, their bit widths converge to a geometric law on 1,2,…**, not to a distribution of growing widths.

## Explicit formula

Use z=z_k in (0,1) solving z d log λ/dz=L/k and write z_* for its limit. Here
```
λ(z)=(3+3z+sqrt(9(1−z)^2+4z))/2,
η(z)=(3+3z−sqrt(9(1−z)^2+4z))/2,
p(z)=(3−η(z))/(λ(z)−η(z)),
σ²(z)=(z d/dz)^2 log λ(z).
```
The saddle is explicit: with a_k=L/k and t=log z,
```
sinh(t/2)=(2a_k−1)/(6 sqrt(a_k(1−a_k))),
σ²(z)=3 cosh(t/2)/(4(1+9 sinh²(t/2))^(3/2)).
```
Let A_k=p(z) λ(z)^k z^(−L) / sqrt(2πk σ²(z)). Then the number of sites read is asymptotic to A_k z/(1−z), and their total number of reported bits is asymptotic to A_k z/(1−z)^2. Divide by (4^k−2^k)/2 for the respective proportions per available fold slot. In particular the exponent for the fraction of read slots is −I(a), where I(a)=log 4−log λ(z_*)+a log z_*. For a uniformly chosen read site the probability of width q tends to (1−z_*)z_*^(q−1). The mean width tends to 1/(1−z_*), and sites sampled by individual reported bit instead have the size-biased width q(1−z_*)²z_*^(q−1).

## Proof

The number with c carries is the cth coefficient of (T(z)^k)_{00}−2^k, T(z)=[[3,z],[1,3z]]. The subtracted term removes the top tape, all in c=0. The positive eigenvalue λ strictly dominates η on the positive real axis, and the leading 00 spectral projection is p(z). Cauchy's Fourier coefficient integral along the circle of radius z gives a Gaussian saddle: near angle zero, log λ(ze^{iθ})=log λ(z)+i a_k θ−σ²(z)θ²/2+O(θ³). Away from zero the tilted matrix has strictly smaller spectral radius. Indeed equality in the entrywise absolute-value comparison would require all edge phases to differ from a common eigenphase only by vertex phases; the two self-loop phases are 1 and e^{iθ}. Compactness makes the gap uniform on angles bounded away from 0 and z in a compact subset of (0,1). The saddle therefore gives [z^{L−q}](T(z)^k)_{00}∼A_k z^q for each fixed q. The same integral in absolute value is O(λ(z)^k/√k), uniformly in the extracted index before the contour factor; this dominates all normalized coefficients by a constant times z^q, so summing or weighting by q is justified. The omitted top term is negligible both for counts and bit totals: A_k grows at exponential rate strictly greater than 3^k because λ(z)>3 and z^(−L)>1. Finally (T(1)^k)_{00}=(4^k+2^k)/2 verifies the denominator.

This is a large-deviation result for the literal fold-source ledger. It does not show that prime adjacency supplies, or requires querying, those bits.
