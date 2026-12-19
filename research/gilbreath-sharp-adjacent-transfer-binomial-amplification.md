# Sharp apex sensitivity to moving one named interior point

Extend [Littlewood's two genuine eight-prime windows](https://github.com/eliottcassidy2000/math/blob/88348fbd687c547b76cfe71632f4f9e8fd7eb5fc/research/littlewood-gilbreath-strict-signed-prime-window-two-hole-alias.md). They move only an adjacent pair of half-gaps, with equal total span, identical parity, and the same strict signs in all comparisons. The question here is how large the hidden apex change can be.

Take n half-gaps numbered 0,...,n−1 and two rows that differ only by +h at j and −h at j+1, with 0≤j<n−1. Suppose all corresponding comparison signs agree and are strict throughout their absolute-difference triangles. Then
```
|apex difference| ≤ |h| binom(n,j+1).
```
This is sharp at every n and every j among positive integer half-gaps, with all signs *positive* and the entire parity triangle unchanged if h is even. Assuming Dickson's conjecture, the same exact amplification ratio occurs in infinitely many simultaneous pairs of genuine consecutive-prime windows of each width and at any prescribed place j. In that prime implication the absolute size of the transfer can be scaled by a common primorial; there is no assertion for a prescribed small transfer such as h=2.

For the upper bound, holding the sign of each comparison fixed makes the difference of two corresponding entries a signed difference of the two differences above it. Thus the linear coefficient of top position i in the apex is a sum of binom(n−1,i) signed paths. The two moved positions contribute at most the sum of their path counts times |h|, which is precisely the stated binomial coefficient. The conclusion does not require interpolating or assuming convexity of the sign chamber.

For sharpness use base x_i=C·2^i and perturb by +h,−h as stated. The ordinary signed forward differences at all depths of the base are again C·2^i. At depth d the perturbation norm is at most 2^d|h|. Take C>2^(n−1)|h|. Both triangles then use only positive signs, and the apex is the ordinary (n−1)st difference. Its two adjacent coefficients have opposite signs and magnitudes binom(n−1,j), binom(n−1,j+1), attaining the upper bound. Equal parity at the top propagates to the entire triangle because absolute difference reduces to XOR. The adjacent transfer keeps the span fixed, and in cumulative coordinates moves exactly one interior marked point. At a central position the amplification is binom(n,floor(n/2)), of order 2^n/√n.

## Conditional consecutive-prime realization

Multiply both half-gap vectors by the primorial of the primes ≤2(n+1). Convert to actual gaps by doubling, and take cumulative offsets starting at 0. Translate the second offset list by a sufficiently large multiple of that primorial so the two windows are disjoint. All 2(n+1) marked offsets now vanish modulo every prime ≤2(n+1). The same small primes therefore have a residue of the running start avoiding all marked zeros. Large primes cannot be covered by this many forbidden residues.

To make the marked primes genuinely consecutive inside each window, choose for each unmarked interior offset a distinct auxiliary prime bigger than the combined offset span. Force that auxiliary prime to divide the running start plus its designated offset. The congruences are compatible by CRT, and no marked linear form ever vanishes at any auxiliary prime because the offsets differ by nonzero integers smaller than that prime. Parametrize the starts by the CRT progression. At a prime not dividing its modulus the list of forbidden residues is just affinely relabeled and remains admissible. Dickson then makes all marked forms prime simultaneously infinitely often, and all intermediate forms are composite for sufficiently large starts. This imports only the stated prime-pattern conjecture, not a claim that an arbitrary interval is controlled by parity or signs. Compare the [CRT mechanism in consecutive-prime tuples](https://arxiv.org/abs/1311.7003).

For the actual-prime witness with small gaps and h=2, use Littlewood's original checked pair, which does not attain the maximum ratio. Neither result is a counterexample to the wall anchored at the prime 2.
