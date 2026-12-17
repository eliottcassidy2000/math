# Two staggered cuts give an exp(O(R)) no-zero periodic lift

The [reciprocal-prime construction](https://github.com/eliottcassidy2000/math/blob/29438613180bc40916be919b077e02502a731650/research/gilbreath-periodic-lift-reciprocal-prime-endpoint-marks.md) bounds gap inflation by exp(O(R log R)). Two prime-power registers with staggered wraps improve this to **exp(O(R))**, independently of tape length, while preserving the wheel and every previously nonzero subtraction sign through depth R.

For R≥1 use period M=2R. Let [i]_M denote the representative from 0 to M−1. Choose periodic integer marks 0≤C_i<6^M by the two CRT rules
```
C_i ≡ 2^[i]_M       mod 2^M,
C_i ≡ 3^[i−R]_M     mod 3^M.
```
The first valuation register resets across the edge before address 0, and the second across the edge before address R. A dependency window with at most R edges cannot cross both reset edges: including both would require at least R+1 edges. So at least one register's valuations rise strictly across that window. Its first site is the unique lowest-valuation mark.

Any actual signed subtraction at depth r≤R, with signs frozen in its dependency tree, has first coefficient ±1 and integral other coefficients. For an absolute-difference cell the same holds after its final sign. On the register that rises over its window, the first term consequently has strictly smaller valuation than every other term. Its stencil on C is nonzero. Unlike a position-value encoding, this does not need wide spacing between valuation levels: the unit at the *first* endpoint prevents cancellation, and the other coefficients can only raise their valuations.

Now replace the original increasing odd tape P_i by K P_i+2Q C_i, with Q the odd wheel modulus and K odd, K≡1 mod Q, K>2Q·2^R·6^M. The first admissible K is within 2Q of the bound. Wheel residues and parity are unchanged. Each specified subtraction has perturbation less than K, by the 2^r stencil bound, so every previously nonzero sign survives. If the frozen stencil on the original tape is zero, the correction is nonzero by the staggered marks; if not, the correction is too small to cancel it. This proves the all-cell claim even when the actual signs at originally zero cells change: the endpoint argument was uniform over all sign choices. Increase and the bound for gaps follow already at depth one. With original gap bound G, the new bound is Q(G+1) exp(O(R)).

The two registers keep separate duties: one need not be monotone across its wrap as long as the other still is. The period is longer than the R+1-address construction, but the numerical marks are exponentially smaller. This is an integer tape lift, not an assertion that the lifted sites are primes.
