# The terminal parity audit on primes needs an endpoint-conditioned target

[Euler's dyadic pooling](https://github.com/eliottcassidy2000/math/blob/749b679b670c2957ba8ac3e8b3d1715c9ca22c13/research/euler-gilbreath-no-hole-terminal-audit-tail.md#dyadic-pooling-makes-biased-input-almost-fair-at-the-terminal-fringe) and [Weil's biased audit](https://github.com/eliottcassidy2000/math/blob/c22bc8fd43e4e3ac482d6ca9c987a1d9184fd14f/research/weil-gilbreath-terminal-fringe-biased-dyadic-law.md) apply to independent binary inputs. For consecutive prime half-gaps there is an exact change of variables that identifies which correlations must replace independence.

Take consecutive odd primes p_0,…,p_n, n a power of two. Let y_i=(p_i−1)/2 mod 2 for 0≤i≤n, and let x_i=y_i XOR y_(i+1), the parity of the half-gap. The fringe apex parity is XOR of all x_i, since n−1 has all its bits set. **It is exactly y_0 XOR y_n.** Hence after conditioning on endpoint phase, the terminal k-bit distribution cannot be closer than 1/2 in TV to *unconditional* fair uniform for any k≥1. The candidate target is uniform on the corresponding (k−1)-dimensional slice, with the apex bit fixed. For k=1 that statement is exact without any mixing assumption.

For a Walsh test on the terminal bank, combine its Pascal rows into an entrance mask m_0,…,m_(n−1). Then

    XOR_i m_i x_i = m_0 y_0 XOR m_(n−1)y_n XOR ⊕_(i=1..n−1) (m_(i−1) XOR m_i)y_i.

This is summation by parts over the binary field. With B=2^ceil(log₂k) the terminal Pascal rows of dyadic n have B-periodic entrance masks, up to reversal of indexing. The apex row is the constant-one mask. Every other nonzero character modulo the apex is represented by a **nonconstant** length-B mask; adding the apex complements that mask without changing its boundary. If its cyclic boundary has r transitions, its actual interior support has (n/B)r−κ prime sites, where κ∈{0,1} is the transition lost at the two endpoints. In particular every nontrivial test on the slice depends on at least 2n/B−1 interior prime signs. For k=2 there is only one such test; its mask alternates and the interior statistic is exactly parity of the number of primes 3 mod 4 in the whole open interval (p_0,p_n).

For any distribution on such windows conditioned on (y_0,y_n), denote the size of the mixed prime-sign expectation for each of these non-apex tests by |β_j|. Parseval and Cauchy–Schwarz give TV from uniform on the endpoint slice at most ½√(Σ_j |β_j|²), with 2^(k−1)−1 terms. If conditioning only on endpoint XOR, keep the endpoint sign factor in the displayed expectation; the same bound applies. This is a reduction to explicit correlations of **consecutively indexed prime residue signs**, not a bound for those correlations. Bounds on individual prime residue frequencies do not give these growing-order products.

## Finite actual-prime illustration

Using all overlapping windows of n gaps among odd primes through 3,000,000, the four terminal parity bits have the following empirical TV distances from the uniform eight-word slice, conditioned only on endpoint XOR. The exact histograms follow; packed bit 0 is the apex. These windows overlap, so no independent-sample inference is made, and the numbers are not monotone with depth.

| n | endpoint XOR 0 | endpoint XOR 1 |
|---:|---:|---:|
| 16 | 0.004162 | 0.002826 |
| 64 | 0.002049 | 0.004809 |
| 256 | 0.002105 | 0.001673 |
| 1024 | 0.004224 | 0.001764 |

```text
16: 13101,13605,13567,13499,13376,13563,13539,13720,13653,13720,13503,13756,13440,13692,13461,13604
64: 13359,13406,13625,13387,13525,13445,13551,13694,13602,13695,13568,13678,13583,13620,13606,13407
256: 13515,13496,13413,13675,13545,13612,13427,13566,13601,13566,13476,13517,13482,13580,13592,13496
1024: 13552,13535,13665,13453,13224,13567,13565,13463,13457,13463,13550,13478,13338,13364,13582,13535
```

Replay: sieve odd primes p≥3, encode each forward gap as ((p_(i+1)−p_i)/2) mod 2. XOR the window into four pools by absolute index mod 4; when sliding, replace the exiting and entering bits in the same pool. For t=0,1,2,3 take the XOR of the pools at right-index residues j with (j & t)=j and put this value in packed bit 3−t. Compare packed bit 0 with the endpoint XOR on every window. This computes the counts above without using the integer differences at all. It does not establish a raw prime-gap parity run bound or an append certificate.
