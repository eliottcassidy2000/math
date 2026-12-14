# Randomized forecast banks beat the deterministic 1/ε exponent

**Proved in the iid arbitrary-history cap-two model at a known cut.** Suppose fair raw parity and biased divided bits with crossover 0<q<1/2. Let D(ε) be the largest, over cuts, of the minimum bank size when every history may mix common forecast laws and must approximate its entire future within total variation ε. Then
```
D(ε) ≤ ε^(−γ(q)+o(1)),
γ(q)=2/[3−log₂((2−3q)/(1−q))] <1 .
```
At q=1/4 this gives γ=0.8837692…, improving the deterministic exponent one. The [common-information lower exponent](https://github.com/eliottcassidy2000/math/commit/33dd8733cf57bcc8e9de558085e97a7f566cfd4d) is about 0.609526 there, so the exact exponent is still open. Unlike a uniform online updater, the encoder here knows the cut and may use the history to mix laws. None of the input law is inferred for primes.

## Fixed-length block: from average synthesis to worst-history synthesis

Take the standard binary symmetric decomposition: latent U fair, and X=U XOR A, Y=U XOR B with independent Bernoulli(a) noises, a=(1−sqrt(1−2q))/2. Then X is fair and Y|X has crossover q. This is the binary example of [Wyner/Cuff channel synthesis](https://arxiv.org/abs/1208.4415). Here a direct second-moment proof gives an explicit error exponent.

For j bits, draw M iid uniform latent words and average their product-conditional laws on (X,Y). The expectation of the chi-square distance of this average from the target joint product law is
```
M^(-1) (2^(r j)−1),    r=log₂((2−3q)/(1−q)).
```
Indeed one coordinate contributes sum_(u,x,y) P(u)P(x,y|u)^2/P(x,y)=(2−3q)/(1−q). The unequal pairs contribute q; the equal pairs contribute 2(1−q)−q²/(1−q). Independence tensors the sum. By Cauchy–Schwarz choose a codebook of M product states with joint TV O(2^(r j/2)/sqrt M). Replacing its X marginal by uniform increases joint TV by at most its previous marginal discrepancy, so the **average row** error has the same order. Each new row is a mixture of the M forecast laws, using the posterior of the latent word given X.

Now make this guarantee uniform without paying an exponential shift budget. At least half the input words have row error at most twice the average. For each history x, a uniform XOR translation sends it into that good set with probability at least 1/2. Take j+1 independent shifts; the union bound over 2^j histories gives probability of any history missing all good translated charts less than one. Use a fixed successful collection. For each x, select the first good shift and mix the bank for that shift, shifting the output back. Translation preserves the target BSC. Thus at most (j+1)M forecast laws suffice with a **worst-row** error O(2^(r j/2)/sqrt M). The selected shift depends on x; it is not an external shared random seed.

## Reassemble the geometrically stopped forecast

By the [product-noise cut](https://github.com/eliottcassidy2000/abstract-structures/commit/5f58e829c37c78418032d593bc1a4b9e0ec8cf78), the next all-even segment length J has probabilities 2^(-j-1) independent of the history. Conditioned on J=j, inverse Pascal reduces the live block to one row of the length-j BSC; the terminating odd symbol and the fair suffix are generated afterward by a history-independent channel. The old XOR mask can be computed from the history, so the bound is uniform in the cut. Already-closed histories require only one law.

Put H=ceil(log₂(1/ε))+O(1). Truncate J>H; that costs at most 2^(-H). Put d=ceil(γH)+O(1). Use exact j-bit rows for j≤d, costing O(2^d) states in total. For every d<j≤H use M=2^d with the translated codebook above, costing only poly(H)2^d across all j. The total error from these j is bounded by a geometric series:
```
Σ_(j>d) O(2^(-j) 2^((r j−d)/2))
 = O(2^(−d(3−r)/2)).
```
Since γ(3−r)/2=1, it fits the error budget after choosing the additive constant in H or d. Choosing J and the appropriate latent state is part of the permissible randomized mixture at the cut. At q>1/2, complement the channel output and replace q by 1−q. At q=1/2 there is no old-mask signal and a single law suffices.
