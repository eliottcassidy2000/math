# Summing the forced periods gives a 3902 floor at 256 rows

**Result.** The unrestricted 256-row additive seam bracket improves to **3902–3968**. The same summation gives a shorter secondary proof of the 128-row value 960 after the shared incidence/code reductions, without the binary cap theorem or a split by directional parity. The new floor does not assert attainability.

Use [Cauchy's empty-direction proof](https://github.com/eliottcassidy2000/math/commit/9fe8953faf958c594d4587bde420f9830d71384f) for the local incidence bound, Walsh weights, and the period argument. Write m_d for the bad count in direction d, M for total errors, E for the set of empty nonzero directions, N=|E|, and I_d=|E∩(E+d)| for nonzero d. If E is sum-free, every d with I_d>0 is occupied. An ordered pair of distinct empty directions contributes to precisely one occupied d, so

    Σ_(d occupied) I_d = N(N−1).

Furthermore the endpoints of the bad pairs in occupied direction d are invariant under every e∈E∩(E+d): the spanning two-plane has four good crossing comparisons, so parity forces its two d-pairs to agree. The endpoints are therefore a union of cosets of span(E∩(E+d)). If I_d>2^j, then 2^j divides m_d. In particular an upper bound on m_d gives an upper bound on I_d. This turns all the local periods into one incidence inequality; no containing affine hyperplane for E is needed.

## 256 rows

Every 128-row half has at least 960 errors, so the shared incidence bound yields 2m_d≥3940−M on occupied directions, and the Walsh formula gives m_d≤M−3840. Suppose M≤3900. Then all occupied counts are between 20 and 60. The uncorrected code length A and the empty word's weight W₀ satisfy 3W₀−2A=120960−31M>0, so E is sum-free (two weight-W₀ binary words cannot sum to that same weight).

There are at most floor(3900/20)=195 occupied directions, hence N≥60. A direction with I_d>64 would have m_d divisible by 64, impossible. For 9≤I_d≤16, divisibility by 8 forces m_d≥24. For 17≤I_d≤64, divisibility by 16 forces m_d≥32. These steps imply the single linear lower bound m_d≥20+3(I_d−8)/14 on every occupied direction (for I_d≤8 just use 20). Summing gives

    M ≥ 20(255−N) + (3/14)[N(N−1)−8(255−N)].

The right side increases for integer N≥60, and at 60 is 4324+2/7>3900. The contradiction and parity give M≥3902. The 3968 upper bound is the three-bit pullback with eight size-32 fibers. At 3902 the displayed sum-free margin becomes −2, so the proof stops there.

## Independent final step at 128 rows

For M≤958, all 64-row halves have at least 232 errors by the already established absence of optimal halves and post-optimum gap. Cauchy's reductions give 11≤m_d≤30 on occupied directions and 3W₀−2A=14384−15M>0. Hence E is sum-free and N≥127−floor(958/11)=40. Now I_d≤32; for 5≤I_d≤8 divisibility by 4 gives m_d≥12, and for 9≤I_d≤32 divisibility by 8 gives m_d≥16. The bound m_d≥11+5(I_d−4)/28 holds throughout. Summing yields

    M ≥ 11(127−N) + (5/28)[N(N−1)−4(127−N)],

increasing for N≥40 and already greater than 1173 at 40. This replaces the cap-classification and directional-parity steps, not the prior exact 64-row result.
