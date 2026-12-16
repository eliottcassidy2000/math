# Higher collision moments of the hidden Mondrian folds

The [full collision law for two seam moves](https://github.com/eliottcassidy2000/math/blob/f5e3be90c32e5a94de0543aa81a0deabbfdc71a4/research/ramanujan-mondrian-hidden-prime-folds-all-digits.md#collision-law-for-the-full-41-area-report) extends to an exact moment spectrum. The change at moment order 2 is qualitative: conditioned on agreement of two reports, a broad range of normal valuations is represented; for three or more reports, near-critical targets dominate.

Fix the regular area coordinates in one of the [local fold charts](https://github.com/eliottcassidy2000/math/blob/e08eeaf504de343bdffc3b48f913fea9aafa0e2f/research/mondrian-hidden-prime-fold-complete-local-lift-law.md). At odd prime p, write the normalized reading as s² mod p^k with s uniform. Let P_k(z) be the probability of z. Then for real r>0,
[
 sum_z P_k(z)^r
 =p^{-kr}left[p^{rlfloor k/2floor}
 +2^{r-1}(p-1)p^{k-1}
   sum_{j=0}^{lfloor(k-1)/2floor}p^{(r-2)j}ight].
]
For integer r this is the probability r independent moves all agree. The isolated term is the zero fiber, of size p^floor(k/2). At nonzero valuation 2j the number of targets is (p−1)p^(k−2j−1)/2, and each has 2p^j roots. Multiplying the number by the r-th power of the fiber size proves the formula. Checked all 75 combinations p=3,5,7, k=1,…,5, r=2,…,6 by directly enumerating all roots.

Consequences for fixed p as k grows:
- For 1<r<2 the moment is Θ(p^(-(r−1)k)). For r=2 it is exactly p^(-k)[1+k(1−1/p)]. For r>2 the exponent changes to Θ(p^(-rk/2)). Thus the normalized Rényi entropy (entropy divided by k log p) is 1 for 1<r≤2, and r/[2(r−1)] for r>2.
- Given two agreeing moves and a nonzero report, j is **exactly uniform** from 0 through floor((k−1)/2). The same conditioning with r>2 gives weight proportional to p^((r−2)j), concentrating j within O(1) of the largest value. Approximating the output as a uniform sample of squares would miss both laws.
- Given **three** agreeing moves, the limiting chance that the common report is exactly zero is p/(p+4) along even k and 1/(1+4p) along odd k. Thus a single additional digit reverses which side of the critical lane dominates at the large hidden primes. This is a statement about multiplicity-weighted samples, not a change in the local image law.

For the full 41-area report at m≥2 in the original residue ball, multiply the normalized slice moment at k=m−2 by p^(-40(r−1)(m−1)). Indeed the 40 regular readings must first agree, and in an integral bijective chart the remaining coordinates are independent uniform samples. The critical-value translations and units then match to the residual precision. At two independent CRT places the moments multiply after retaining those same regular readings. No statement is made about sampling positive tilings or selecting valid discrete seams.

The [delayed Witt read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/delayed-witt-coordinate-and-coherent-read.md) supplies the first two missing digits; [marked crown budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md) suggest conditioning on the same 40 readings before comparing the normal response; [the binary likelihood atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-binary-likelihood-exponent.md) separates a sampling law from the support that it lives on. In particular these moments do not override the [positive-area global cutoff](https://github.com/eliottcassidy2000/math/blob/9f12431543a081b53bdf477b03175b0e5a978223/research/mondrian-hidden-prime-crt-conservation-cutoff.md).
