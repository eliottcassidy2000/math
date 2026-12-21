# Exact Markov exponent for the binary-background Gilbreath spike

Start with [Erdős's exact Pascal cap and sufficient maximizing-cycle test](https://github.com/eliottcassidy2000/math/blob/41b5676fe93573ec3da659d5763350f5f487e09d/research/erdos-gilbreath-periodic-gate-sharp-boundary-cap.md) and the archive's [address-versus-survival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). Here is a converse for the restricted model, even when the source's maximizing cycle is not dyadic. The source has finite memory r and **strictly positive** conditional transition probabilities. No source model for primes is asserted.

Fix cap M≥2 and put K=M−2. A length-T gate word is eligible if some binary background and height at most M keep the marked spike above one through T double steps. Let Q_T be the probability of that event under the stationary source. The exact least-cap law says eligibility is equivalent to at most K ones in the length-T named temporal Pascal column.

For each power of two P≥r let rho_P be the maximum, over P-periodic gate words with temporal Pascal charge ≤K at the chosen phase, of the geometric mean of the P cyclic conditional transition factors. Allow all words of period dividing P. Set p_min equal to the least transition probability and C=log(1/p_min). Then
```
lim_{T→∞} Q_T^(1/T) = sup_{P dyadic} rho_P = rho_*,
0 ≤ log(rho_*/rho_P) ≤ r C/P.
```
Thus the same finite dyadic period optimization approximates the exponent to certified precision. No e.g. odd-period maximizing-cycle witness is required. This is an equality only for the binary-background event, not arbitrary bounded-height backgrounds.

## Why every aligned block is itself a legitimate periodic comparison

Inverse Pascal transformation of the binary gate word b writes it over F₂ as a sum of at most K masks f_j(i)=1[j is a bitwise subset of i], one mask for each charged temporal index j. The finite transform is self-inverse: the coefficient for a strict submask is an even power of two, and for equality it is one.

Consider indices i=mP+u, 0≤u<P, in a full aligned dyadic block. Write j=JP+v. Then f_j(mP+u)=1[J is a submask of m]·f_v(u). Retaining the masks whose high bits are admitted, and canceling duplicate low masks, gives at most K low masks in the block. Hence the block itself, repeated periodically on its own, has charge at most K at phase zero. It need not have the same charge or labels as its neighbors.

## Compare the probabilities, then pass to the limit

Among the cyclic conditional transition factors of one block and its actual factors in the long word, only the first r can differ. Each log factor lies between −C and zero. Thus a full aligned block contributes at most P log rho_P + rC in log probability. At the beginning of a stationary prefix one can use the same estimate by conditioning on the pre-prefix history and then averaging. The last partial block has probability at most one. There are at most sum_{j≤K} binom(T,j) eligible length-T words by Pascal invertibility. The polynomial count and the block comparison imply limsup log Q_T/T≤log rho_P+rC/P.

Conversely, the repetition of any P-word counted by rho_P has the same cap at every horizon, since its temporal column vanishes from time P on. Its prefix probability has exponent rho_P (positive transitions ensure positive stationary histories). This gives the lower limit. Larger dyadic periods include all smaller comparison words unchanged. Applying the block comparison to arbitrarily large dyadic periods shows log rho_*≤log rho_P+rC/P, proving both claims.

Positivity is used in a specific place: a block that occurs with its actual history might have a zero-probability wrap when repeated. This proof cannot compare their logarithms through a fixed constant in that case. The exact alignment argument, however, is independent of the source and retains its content even with forbidden transitions.

Parallel results: [Riemann independently obtained the same general rate formula](https://github.com/eliottcassidy2000/math/blob/09dc937cb7e222db1729b57a942b2b7a7aa5d067/research/riemann-gilbreath-finite-memory-pascal-periodic-rate.md). [Erdős obtained a stronger finite search criterion when the cap is three](https://github.com/eliottcassidy2000/math/blob/5a45f505f10d1c7fc2abe305e03f77febbb156e5/research/erdos-gilbreath-cap-three-exact-finite-memory-exponent.md). The [order-two example](https://github.com/eliottcassidy2000/math/blob/09dd03dadcc200f6c10b7d6569d4eb938aef6394/research/weil-gilbreath-order-two-markov-forbidden-optimal-cycle.md) shows why this differs from unconstrained maximum cycle mean.
