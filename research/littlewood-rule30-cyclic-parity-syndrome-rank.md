# Exact rank of the cyclic Rule 30–Gilbreath parity syndrome

The [all-depth XOR obstruction](https://github.com/eliottcassidy2000/math/blob/216763611453c0bc427b0689d33fe184b08016dd/research/littlewood-gilbreath-xor-commutation-all-depths.md) is local. Its global parity on a freely chosen cyclic tape has a different, exact law.

Let the ring have m sites, S be the cyclic shift, D=1+S, and e=2^v₂(m). For n≥1 sum the two orders of applying Rule 30 and Dⁿ over all sites, mod 2. The resulting bit is
```
Q_n(x) = Σ_i (Dⁿx)_i (Dⁿx)_(i+1).
```
Indeed any Dⁿ output has total parity zero, and Rule 30's linear part also sums to zero on Dⁿx. Its only remaining term is the adjacent product. If m is a power of two, Q_n vanishes on every tape exactly when n≥m/2 (for m≥2); with an odd divisor of m greater than one it never vanishes on every tape.

More precisely its polar bilinear form has rank
```
R = m − min(e,2n+2).
```
For uniform independent bits on the m-site ring the syndrome is exactly fair precisely on the boundary n=e/2−1≥1. At every other positive depth its signed bias has absolute value 2^(−R/2), so its probability of zero is 1/2±2^(−R/2−1). The sign is not needed for the vanishing classification. This is a polynomial statistic on freely assigned ring tapes, not a statistic of a prime tape or of the Rule 30 single-seed center column.

## Proof

The polar operator is the product (1+S⁻¹)ⁿ(S+S⁻¹)(1+S)ⁿ, which equals S^(−n−1)(1+S)^(2n+2). In F₂[S]/(S^m−1), the multiplicity of the root S=1 is e and the shift factor is invertible. This gives R immediately.

On the radical Q_n is a linear, shift-invariant functional. The radical lies inside ker D^e, the e-periodic tapes, and their restriction to one period preserves the quadratic value because m/e is odd. In the length-e ring write j=min(e,2n+2); the radical is generated as a shift module by D^(e−j)δ, where δ is one live bit. Thus it suffices to evaluate the ordinary adjacent-pair parity on D^bδ with b=e−j+n. If b≥e the tape is zero, and if b=e−1 on an even ring it is all ones with even adjacent-pair count. For 0<b<e−1 there is a closing zero, and the parity of adjacent occupied pairs is one iff b is all ones in binary. To see this, the support consists of binary submasks of b. Let t be its number of trailing ones; the occupied runs have length 2^t and their number is 2^(popcount(b)−t). If t=0 there are no adjacent pairs; otherwise each run contributes an odd number, so one obtains odd parity iff popcount(b)=t. For b=0 a lone point contributes zero on an even ring. If e=1 the radical is constant and Dⁿ kills it for n>0.

When 2n+2<e, the exponent b=e−n−2 lies between e/2 and e−2, and cannot be all ones. When 2n+2≥e we have b=n; within the allowed range the only odd-return exponent is e/2−1. This gives the exact fair boundary. The standard finite quadratic character-sum identity gives magnitude 2^(−R/2) off that boundary: squaring the normalized exponential sum reduces it to the normalized sum of (−1)^Q on the radical. In particular Q is identically zero exactly when rank is zero and it is zero on the radical. The vanishing classification was also checked exhaustively for ring lengths 2 through 10 and depths through twice the circumference.
