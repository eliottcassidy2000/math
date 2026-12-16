# A 3^h table mark has exact shortest shortcut return h

For either signed Collatz shortcut rail, use the signed table coordinate z=4sx+1 at magnitude x>0; its physical size is |z|. Its shortcut rule is z↦3^b(z+1)/2 for source parity b∈{0,1}. If a table divisible by 3^h is followed by another divisible by 3^h at a positive shortcut lag, the lag is at least **h**. The bound is attained on both rails. More sharply, at lag h there is just **one** named parity word: it is 1 at h=1 and 1^(h−2)01 for h≥2. The latter spends 2h−1 elementary full steps; no claim about the smallest possible elementary lag among all longer shortcut words is needed here.

This improves the generic [prime-layer carry-spacing budget](https://github.com/eliottcassidy2000/math/blob/78e0148f0b763172d3e6237e55c63594c1207deb/research/collatz-shared-prime-power-quotient-spacing-budget.md) on the shortcut clock for p=3 and does not require *every* intervening odd table to keep the mark. That distinguishes it from the [deep persistent hop alphabet](https://github.com/eliottcassidy2000/math/blob/9a02338131540e0df9dce2c9512e4a8642f9b223/research/collatz-deep-persistent-suffix-isometry.md).

## Proof from the actual carry numerator

For a word of length j write
```
2^j z_j = 3^o z_0 + C_j,
C_0=0,   C_(i+1) = 3^(b_i)(C_i+2^i).
```
All carries for j≥1 are positive odd integers and satisfy C_j≤3(3^j−2^j), with equality only for all ones, by the strict monotonicity of the recursion and comparison with the all-one word. When 3^h divides both endpoint labels, 3^h divides C_j. If j<h then C_j<3^h, impossible.

At j=h the bound gives C_h<3·3^h, and oddness forces C_h=3^h. When h≥2 the last bit must be 1. Indeed if a solitary zero ends the word and is preceded by a 1, then the last carry is nonzero modulo three. If the word ends in two or more zeros, its carry is at most the carry for all ones in its first h−2 steps and zeros thereafter, namely 3^(h−1), again too small. With last bit 1 one needs C_(h−1)=3^(h−1)−2^(h−1), which is not divisible by three; thus the preceding bit is 0. The required C_(h−2)=3(3^(h−2)−2^(h−2)) attains the all-one upper bound, giving precisely 1^(h−2)01. The single-step case is immediate.

This word has C_h=3^h. Its named parity cylinder prescribes one class for the magnitude x modulo 2^h; simultaneously requiring 4sx+1≡0 mod 3^h is a coprime congruence. CRT therefore realizes infinitely many positive starts on both signs. Moreover for h≥2 its return has exactly valuation h, since the multiplier on z_0 is 3^(h−1), so the seed term is divisible by 3^(2h−1), strictly deeper than the carry.

The short word in the denominator book is a specific geometric route, not a generic mark. Bigger simultaneous initial and terminal 3-adic valuations necessarily require a longer route. This is a spacing theorem on the named graph, not a proof or disproof of Collatz.
