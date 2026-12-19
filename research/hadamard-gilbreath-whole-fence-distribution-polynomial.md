# A finite polynomial determines the late CRT hole-count distribution

[Shannon's fence ranking reversal](https://github.com/eliottcassidy2000/math/blob/f8c3546421f6e30282ffeb61a727c19aa759eecc/research/shannon-gilbreath-five-fence-asymptotic-ranking-reversal.md) uses the leading union bound for the unguarded holes. Keeping all intersections gives the entire expansion, in the **exact Mertens product** rather than replacing it early by a logarithm.

Let X be a finite admissible set of prime marks, H the finite set of distinct holes (disjoint from X), and ν_p(S) the number of residues hit by S. Choose a uniform start class modulo the product of primes ≤B, conditioned on avoiding divisibility at all marks. Let U_B be the number of holes not divisible by any of these primes. Put
```
m_B = ∏_{p≤B}(1−1/p),
C(S) = ∏_p [(1−ν_p(X∪S)/p)/(1−ν_p(X)/p)] (1−1/p)^(−|S|),   S⊆H.
```
The product is zero if X∪S is inadmissible. Otherwise its tail converges absolutely, since beyond the diameter of X∪H its factors are 1+O_{X,H}(p^(-2)). Thus C(S) is the usual ratio of singular products for the two marked sets, in the same named coordinate frame.

## Complete probability generating function

For any nonempty S⊆H, CRT gives
```
Pr(all holes in S are unguarded) = C(S) m_B^|S| [1+O_{X,H}(1/B)].
```
For an inadmissible S this probability is exactly zero for all sufficiently large B. The error in the nonzero case follows by comparing the missing product with 1: ∑_{k>B} k^(-2)=O(1/B). Therefore
```
E[z^U_B] = Σ_{S⊆H} C(S) ((z−1)m_B)^|S| + O_{X,H,z}(m_B/B).
```
The identity before approximation follows by expanding ∏_{h∈H}(1+(z−1)1[h unguarded]); no independence between different holes is asserted. The error is uniform on bounded z sets. In particular the probability of a complete fence is
```
1 − m_B Σ_{|S|=1}C(S) + m_B² Σ_{|S|=2}C(S) − … + O(m_B/B).
```
Since m_B is of order 1/log B, the error is smaller than every fixed power of m_B. When two placements have equal first-order sums, the first different alternating coefficient gives the eventual ordering. The formula also distinguishes a rare exact number of unguarded sites from the probability of any occurrence. The relevant objects are intersections of named holes, not just the first guard cutoff or a sum of individual densities.

These are uniform CRT class probabilities. No primality of the marks, composite-factor distribution at actual starts, or transfer to true consecutive-prime windows is assumed.
