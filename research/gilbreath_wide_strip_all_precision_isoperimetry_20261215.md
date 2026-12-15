# A consecutive wide strip is uniquely cheapest at every dyadic carry precision

Combine the [mod-4 interval isoperimetry](https://github.com/eliottcassidy2000/math/blob/004e3c555efac6b5ac9b32ccbe144f302b78a09d/research/nemenyi_gilbreath_consecutive_outputs_uniquely_minimize_mod4_carry_bank_20261215.md) with the [all-borrow saturation threshold](https://github.com/eliottcassidy2000/math/blob/67f0cd6a4458e6e1bed5a1952b52b14e414992e9/research/gilbreath_shared_carry_all_borrows_exact_saturation_and_block_decoder_20261215.md). This is an extremum for the specified named correction register, not an optimization over nonlinear decoders for actual prime signs.

Let N=2^k, k≥1, fix an output set A of size B, and ask for the row modulo 2^s, s≥2. Write C_i(A) for the total over Pascal rows u<N of |A+S_i(u)|, with S_i(u) consisting of offsets whose binomial coefficient has valuation ≤i. The bit cost is
```
cost_s(A) = C_0(A)+…+C_(s−2)(A).
```
Each site of least valuation v is counted once at each threshold ≥v, so exactly s−1−v times, if positive.

If B≥N/2, a consecutive strip I has C_i(I)=C_0(I) for **all** i: each mod-4 support already fills the whole possible interval in its row. On the other hand C_i(A)≥C_0(A) for every A. Mod-4 isoperimetry gives C_0(A)≥C_0(I), strictly unless A is consecutive up to translation. Therefore the minimum cost at every precision is
```
(s−1) [N B + N(N−1)/2].
```
Every nonconsecutive placement costs at least s−1 more bits. At N=32 and B=16, the exact minimum is 1,008(s−1): 2,016 at mod 8 and 7,056 at mod 256. This resolves the mixed-bit extremizer for wide strips, but not for narrow ones at every precision.

## Narrow strips: an exclusion certificate and eventual uniqueness

Let H(A)=Σ_(u<N)|A+[0,u]|, the cost in **sites** after all borrows are allowed. Let δ=H(I)−C_0(I) and Φ(I)=Σ_(u,x) m_I(u,x), the sum of all least valuations across those sites on the consecutive strip, as computed by the all-borrow decoder. In the supported high-precision range s≥k+1 every site is active and cost_s(A)=(s−1)H(A)−Φ(A). Every positive valuation is at most k−1, hence
```
Φ(A) ≤ (k−1)[H(A)−C_0(A)].
```
For a nonconsecutive A write h=H(A)−H(I)>0. To see strict positivity, each sumset A+[0,u] has size at least B+u, and the u=1 term increases by the number of gaps between consecutive components. Since C_0(A)≥C_0(I)+1,
```
cost_s(A) − cost_s(I)
 ≥ (s−k)h − (k−1)(δ−1) + Φ(I).
```
Thus for any width, sufficiently high precision again has a unique consecutive minimizer. More usefully, for particular s one can rule out all placements whose full bank exceeds the consecutive full bank by h>( (k−1)(δ−1)−Φ(I) )/(s−k). This bound is conservative; the exact narrow-strip transition for small s remains a separate question. Formulae in both regimes count shared addresses, not independent signs or the wall from 2.
