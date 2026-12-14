# Wall-template defects cannot all hide on one rank scale

Use [the shifted Lucas influence law](https://github.com/eliottcassidy2000/math/blob/864171575285bf0035b8d89dbd4116a36ede3949/research/gilbreath_weighted_wall_template_defects_hockey_stick_20261214.md), [the off-anchor spectral bound in fixed power bands](https://github.com/eliottcassidy2000/math/blob/04a6155d578700636ddfa31c9a8b3b4f024cadb7/research/gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md), and [the atlas's curried Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md).

Let W_j be the true prime-wall bits (zero-based). Fix 0<theta<u<v<=1. Compare W with any dyadic-periodic wall template T whose period q<=N^theta. Define D={j:W_j differs from T_j} through wall depth N-1. For every sufficiently large N, uniformly in the template, **D contains a defect in each specified power band N^u<j+1<=N^v**. More quantitatively, for every epsilon>0,
\[
\sum_{\substack{j\in D\\N^u<j+1\le N^v}}2^{-\operatorname{popcount}(j+1)}
\gg N^{-v(1-\beta+\epsilon)}
\]
where beta is the rightmost zero supremum of L(s,chi_4), in particular with beta replaced by 1/2 unconditionally. This is bandwise, not merely a lower bound on a sum over an entire prefix.

## Proof: absorb every earlier defect into the template

Applying the binary Pascal inverse and then summing gap bits changes prime-sign bit at rank i by `[j+1 is a bit-subset of i]` for a defect at j. Write the bit-valued signs additively. The template T alone predicts signs constant from rank q on: its q-th forward difference vanishes since q is dyadic and T is q-periodic. Hence all inverse-Pascal top coefficients of index i>=q vanish.

Adjoin to this template **all** defect columns with j+1<=floor(N^u), regardless of how many there are. Each such column depends only on the bits from the least significant position through the highest bit of j+1. They are all periodic with periods dividing one power of two at most 2 N^u. This yields a single sign template of period at most 2 N^u past rank q. At the other end, every column with j+1>N^v is identically zero on ranks through floor(N^v), since a bit-subset cannot be larger than the rank containing it.

Choose u' strictly between u and v. On ranks from ceil(N^u') through floor(N^v), all discrepancies between the actual signs and this new periodic template are consequently supplied by the stated band of wall defects. The period bound 2 N^u is smaller than N^(v-delta) for a fixed delta>0. The off-anchor sign Hamming theorem gives more than N^(v(beta-epsilon)) errors in the selected rank interval. An individual column has at most 2(floor(N^v)+1) 2^(-popcount(j+1)) ones up to that interval's endpoint: pad to a power of two and count the supersets of its binary index. Sum to get the inequality. No claim of independence of the columns is needed.

In particular, take any fixed number of disjoint power bands above theta. The number of errors in the wall tends to infinity uniformly over templates of period <=N^theta, even if an arbitrary earlier portion through N^theta is left free. The new point is the **location of wall errors**; a few influential low-popcount addresses from older scales cannot pay every test, since the comparison absorbs them. This does not force a polynomial unweighted count without an address restriction, recover integer heights, or close a specific first-failure tier.
