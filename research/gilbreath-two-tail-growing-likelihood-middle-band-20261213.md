# A growing middle band of the two-tail likelihood is neutral in probability

Start from the [fixed-wheel L² likelihood law](https://github.com/eliottcassidy2000/math/commit/a7decf4f612e4ee0a4c1bfefe59f5b18da2c419f), [far diagonal tail](https://github.com/eliottcassidy2000/abstract-structures/commit/019b9a41f2a93d92c206ad9ab75fc1bc162fe652), and [unconditional lower bound for the number of fully wheel-admissible shapes](https://github.com/eliottcassidy2000/math/commit/570e1c10b8e2c866aa09acb7e0e1a9623540221d). This is still a statement about the distribution of admissible shapes, not occurrence of prime tuples.

For a fixed ε>0, select an admissible two-tail shape uniformly at cap 2^k. Write W=(log k)^4. Then:
1. The sum of non-Artin log-likelihoods for primes W<p≤k^(1/2−ε) tends to **zero in probability**, and in L².
2. For W<p≤k^(1−ε), the same conclusion holds for the *centered last-edit response*: freeze the penultimate edit U and subtract, prime by prime, the mean over a uniform terminal edit V mod p. This isolates the remaining part as the conditional mean carried by the shared mark, not lost factors from the last edit.

Use the relative factor R defined by the ratio of available residue fractions after inserting the two offsets, normalized by (1−1/p)^2. In both ranges p≤k^(1−ε), so the unchanged dyadic prefix already contains the entire negative powers of two orbit modulo p. Non-Artin primes leave m≥(p+1)/2 usable starting residues before the edits. Thus |log R_p|≪1/p and its exact uniform residue mean is O(1/p²), since the mean of R_p is 1.

## Full log response below the square-root scale

First sample the entire integer window 0≤u≤k−3, 0≤v<k+u(u+1), before applying admissibility. Its residues modulo d are uniform up to O(d/k) in total variation. Indeed the u-marginal weights are increasing and decomposable into full residue blocks; the sum of their variations and the incomplete block is O(d k²), compared with total mass of order k³. At fixed u, reducing v mod d has variation O(d/(k+u(u+1))); weighting by the slice sizes gives O(d/k²) after summation. The change to the two offsets is invertible modulo odd d.

Subtract the uniform residue means. At p≠q the exact uniform law modulo pq has zero centered cross moment; the total variation error times the sup product bound gives O(1/k) per pair. Diagonal second moments are O(1/p²). Consequently the unconditioned mean square for the band W<p≤T is O(1/W+T²/k), with the sum of the uniform means itself O(1/W). The admissible subfamily has proportion ≫P(k)^2≫1/(log k)^2 by the cited unconditional shape bound and the ordinary full prime product bound. Divide the unconditioned nonnegative second-moment bound by that proportion. With T=k^(1/2−ε) this tends to zero.

## Centered terminal response almost to k

For each fixed u, the terminal v range is one interval of length L=k+u(u+1). The conditional centering makes the cross moments vanish on a complete pq period, now with discrepancy O(pq/L) rather than O(pq/k). The conditional mean square is O(1/W+T²/L). Restrict first to u≥k/(log k)^2, so L≫k²/(log k)^4. Divide by the same admissible fraction after averaging and take T=k^(1−ε). On the remaining u-slices the raw geometric mass fraction is O((log k)^−6), and the absolute response (even by the elementary harmonic sum over all integers up to k) is O(log k); after conditioning the contribution to the second moment is O((log k)^−2). This proves the claim without assuming conditional independence after the full sieve.

Together with the earlier bound for primes above k², this separates two genuinely different remaining effects: the shared-penultimate conditional mean above square-root scale, and clocks near/above k where the descending prefix need not yet cover its orbit. No exchange of the iterated limit for a diagonal limit is asserted for those residual bands.
