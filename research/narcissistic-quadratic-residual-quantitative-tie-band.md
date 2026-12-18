# Quantitative bounds on ties in the residual quadratic covariance

The [residual sign table](https://github.com/eliottcassidy2000/math/blob/53c533d02614b5d957c0cafe8cd3ad522bfc4990/research/heraclitus-narcissistic-quadratic-residual-covariance-signs.md) proves the random CRT log product has no atoms after removing the factor at 5. The same fair-coin decomposition yields a **uniform finite-band bound** and a uniform long-interval approximation to the limiting sign frequencies (also on any fixed exact residue class at 13 and 17).

Write C_p(t)=1+(pW_p(t)−16)/(p−2)^4. At a split prime p≥13, the jump of log C_p from its minimum, W_p=0, to any other value is at least c/p³ for an absolute c>0, by the mean-value theorem for log. Use the fair-coin mixture of the cited proof: a prime is eligible with probability 10/p, then an independent fair coin selects zero or a positive jump (with its size sampled beforehand). For 0<δ sufficiently small, only use primes p≤Y=(c/(2δ))^(1/3), excluding any fixed primes. Conditional on all jump sizes, eligibility, and all other coordinates, any δ-wide interval contains an antichain of eligible subsets: a strictly nested pair differs by at least 2δ. With J eligible primes the probability is at most O((1+J)^(-1/2)) by the central binomial bound. Since J is a sum of independent indicators with mean μ=10 sum 1/p over these split primes, Chernoff bounds J<μ/2 with probability exp(−Ω(μ)). Therefore, uniformly in u,
```
P(log R is in [u,u+δ]) ≪ (1+μ)^(-1/2)
                     ≪ (1+log log(1/δ))^(-1/2).
```
The last bound is standard Mertens growth for the class 1 mod 4. The same estimate holds for any truncation containing all primes through Y; fixing any finite collection of residues only changes the implied constant.

**Moving intervals of lags.** Truncate at Z; since the logarithmic factors converge absolutely with pointwise size O(p^−3), the discarded tail is O(Z^−2) uniformly for every integer lag and every random residue choice. Away from a band of that size around zero, the sign of the log product agrees with the sign of its truncation. The truncated frequencies, including the uncertain band, have period dividing the product P_Z of the split primes through Z (and the fixed modulus if needed); on an interval of length H the difference from full-period frequency is O(P_Z/H), regardless of the left endpoint. Choose Z=c_0 log H with c_0 small using the Chebyshev bound log P_Z=O(Z). Then P_Z/H≪H^(-1/2), and Y from the band bound is O(Z^(2/3))<Z. Combining the two errors gives an unconditional, uniform bound
```
O((1+log log log H)^(-1/2))
```
for the difference between each empirical sign frequency and its conditional CRT-limit frequency, for sufficiently large H. This deliberately makes no sharpness claim. It concerns the **sieve covariance prediction**, not any prime-pair frequency or the Hardy–Littlewood triangle deficit.
