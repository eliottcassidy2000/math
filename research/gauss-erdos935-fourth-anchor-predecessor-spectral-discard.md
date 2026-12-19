# A spectral discard bound just on the predecessor of the fourth-power anchor

The [direct triple transfer](https://github.com/eliottcassidy2000/math/commit/0b7e0a89c67024612f267f847900d72050e36b20) concerns total discard on the original marked triple. The short-factor identity lets one put a power lower bound on *one named predecessor*. This deduction uses the same announced height theorem; it is not a new proof of that external theorem.

Suppose the remainder-8 threshold-12 site has unit discard. Write it as X=W⁴, W≥2. The allowed positive valuations of W are multiples of 3 or of the form 5+3a, a≥0. In particular W is 3-full. Put P(t)=∏_(p∥t)p. The odd prime divisors of W−1, W+1 and W²+1 are pairwise disjoint. Keeping all three factors gives the exact identity:
```
P(W−1)P(W+1) · P_odd(W²+1) = 2^[W odd]·P(W⁴−1).
```
Here P_odd means omit 2. The factor of 2 follows because for W odd exactly one of W±1 has valuation one at 2, W²+1 has valuation one, and their product has valuation at least four. For W even all three factors are odd. In particular P(W−1)P(W+1)≤2P(W⁴−1).

Apply the transfer from [Theorem 15.3 of OpenAI's December 14 manuscript](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/paper.pdf) to the **smaller** triple W−1,W,W+1. Since B₃(W)=W and P(W)=1, it gives
```
P(W−1)P(W+1) > W^(2.03 c)/2400,
c=(12√3−19)/21.
```
Every exponent-one prime at the predecessor is discarded by B₁₂. Therefore the predecessor's discarded factor by itself satisfies
```
 (W⁴−1)/B₁₂(W⁴−1) ≥ P(W⁴−1) > X^η/4800,
 η=2.03 c/4≈0.043128.
```
The other neighbor can be arbitrary. Thus, conditional on the announced height theorem, a pure fourth-power anchor with bounded predecessor discard cannot persist at large heights even without the other two-site support conditions. For even W, remove the factor of two in the denominator. This is a bound on a one-anchor stratum, not the unrestricted #935 exponent.
