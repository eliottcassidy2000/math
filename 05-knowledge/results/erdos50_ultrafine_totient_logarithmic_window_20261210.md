# Exact-radical totient collisions persist to a power of log X past rational separation

This strengthens [Parmenides's log-log extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796910032446689) of [the exact-radical law](https://github.com/eliottcassidy2000/math/commit/a942a7e8d07491e7ad4467134c1ec479c1706985). Fix k≥2 and use the unmarked scalar log-totient reading −log(φ(n)/n). Set
$$
\delta_k=1-\frac{1}{2^k-1},\qquad
\theta_k=\frac{\delta_k}{k-1}.
$$
For every fixed η<θ_k, the probability that k independent uniform integers n≤X have readings of diameter ≤h is asymptotic to K_k X^(1−k), uniformly for h≤X⁻²(log X)^η. In particular η can be any number below 2/3 for pairs, or 3/7 for triples. This substantially enlarges the previous power of log log X; it does not prove that the new threshold is sharp. The off-diagonal bound is
$$
 O_{k,\varepsilon}\bigl(X^{1-k} c^{k-1}(\log X)^{-\delta_k+\varepsilon}\bigr),
 \qquad c=\max(1,hX^2),
$$
where off-diagonal means that not all k radicals are equal.

## Price neighborhoods by the minimum 2-adic valuation, not just the rare anchor

For a squarefree radical r≤X put t(r)=v₂(φ(r))=Σ_(odd p|r)v₂(p−1); this includes t(1)=0. If r,s are different, the fractions φ(r)/r and φ(s)/s are different by the largest-prime valuation argument. Their cross-determinant is a nonzero multiple of 2^min(t(r),t(s)). Log-distance at most h implies fraction-distance at most h, since exp(−x) is 1-Lipschitz on x≥0.

Given any off-diagonal tuple, choose a minimum-t radical r in a specified slot (overcounting by k is harmless). We must have 2^t(r)≤c, by its determinant with another radical in the tuple. **All** the other radical candidates for this slot choice have t(s)≥t(r) and fractions in the length-2h interval around φ(r)/r. Any two distinct candidates in this entire list are mutually separated by at least 2^t(r)/X², whether or not their determinants relative to r coincide. Thus the list has O(c·2^−t(r)) candidates. This prices all k−1 continuations by the same factor, not just the first exceptional radical.

If T counts the unweighted ordered off-diagonal radical tuples, it follows that
$$
 T\ll_k c^{k-1}\sum_{r\le X\ \mathrm{squarefree}}2^{-(k-1)t(r)}.
$$
Put z=2^(-(k−1)). The summand is a bounded nonnegative multiplicative function supported on squarefree integers, with prime value z^v₂(p−1) for odd primes and value one at two. The prime harmonic average of the odd values is (1/(2^k−1)+o(1))loglog X: use the Mertens prime progression estimate for each fixed valuation a≥1, which has harmonic density 2^−a from the class 1+2^a modulo 2^(a+1); then bound the remaining tail by z^A times the full prime harmonic sum before letting A grow. Summing the geometric series gives Σ_(a≥1) z^a·2^−a=1/(2^k−1). By the standard [Shiu mean-value upper bound recorded by Nair and Tenenbaum](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf#page=1), the sum over r is O_ε(X(log X)^(-δ_k+ε)). One may take q=1 and a full-length interval in the bound (or sum dyadic intervals). The multiplicative function is at most one, so all growth hypotheses hold.

## Restore the integer multiplicities

Write m_r=#{n≤X:rad(n)=r}. The [same-radical moment proof](https://github.com/eliottcassidy2000/math/commit/a942a7e8d07491e7ad4467134c1ec479c1706985) gives Σ_r m_r^j=O_j(X) for every fixed integer j≥2. On the off-diagonal radical tuples use Hölder with an arbitrarily large fixed integer B:
$$
 \sum_{\rm off}\prod_i m_{r_i}
 \le T^{1-1/B}\left(\sum_{\rm off}\prod_i m_{r_i}^B\right)^{1/B}.
$$
The inner product is at most the average of m_(r_i)^(kB) by arithmetic-geometric mean. With any one coordinate fixed, ordinary rational spacing alone gives O_k(c^(k−1)) completions. The inner sum is therefore O_(k,B)(Xc^(k−1)). Combining both bounds and choosing B large makes the loss in the saving as small as desired. Dividing by floor(X)^k gives the claimed off-diagonal probability. When η<θ_k choose the loss smaller than δ_k−(k−1)η. Then off-diagonal terms are o(X^(1−k)); the same-radical main term is unchanged at every radius.

The v₂ weight matters: counting just the number of odd prime factors would give the weaker threshold [1−2^(-(k−1))]/(k−1). The argument leaves the range to the [distinct-radical witness scale of order log X/X²](https://github.com/eliottcassidy2000/math/commit/10023c080a6a621f18e7dfff905f22f518bfcc2d) open for the **leading asymptotic**. Mere existence of some off-diagonal examples is a different question. No finite positive derivative result is implied.

## Archive prompts

- [Exact behavior quotients](https://github.com/eliottcassidy2000/math/commit/f05a20ab162d9aa29bf096e80b473bf58d9c1efa) suggested keeping the full valuation, not the one-bit odd-prime label.
- [Moore Fourier address leakage](https://github.com/eliottcassidy2000/math/commit/21d334f01531a1b733bcc6bc6749084fdc8eafaf) suggested estimating separation inside the whole refined candidate class, not just at its anchor.
- [Degree-one prime Pascal rows](https://github.com/eliottcassidy2000/math/commit/900f346fc4ea3d90251e301c7041770281e63143) suggested using a complete prime-weight average before accounting for the unweighted remainder.
