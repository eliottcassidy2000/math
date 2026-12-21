# One is the unique uniform append length that balances the tiled apex

[Weil's one-cell collar](https://github.com/eliottcassidy2000/math/blob/66ea16349a98ce4575ef0f559e5769ae60d465b2/research/weil-gilbreath-tiled-apex-selector-count-and-one-cell-collar.md) makes the literal apex of the tiled binary carrier split evenly at every rung. The length-one repair is not merely the shortest: **every other fixed append-only length fails at infinitely many rungs**, regardless of the bits appended, provided those bits are common to the whole fibre.

Start with r blocks 0?1, with independent middle bits at zero-based positions 3j+1 for 0≤j<r. Append any common binary word of length h. Consider r large enough that the final row lies in the binary regime; for the h=1 assertion this includes r=1. With D=3r+h−1, the apex is an affine linear function of the middle bits over F2. Its coefficient at position i is binom(D,i) mod 2. Thus it is evenly split iff there is a binary submask i of D such that **i≡1 mod 3 and i<3r**. The appended bits affect only the constant offset. Here a 1-bit in an even exponent contributes 1 mod 3 and one in an odd exponent contributes 2 mod 3.

If h=1, then D=3r is divisible by 3. If D has a set bit in an even exponent, that bit is a proper submask of D (which is not a power of two), and it qualifies. Otherwise D has a multiple of three set bits in odd exponents. The sum of any two is a proper submask of residue 1, so it qualifies as well.

If h is not 1, take arbitrarily large k in one of the following examples and define r=(D−h+1)/3:
- **h≡0 mod 3**: take D=2^(2k+1). Neither submask has residue 1.
- **h≡2 mod 3**: take D=2^(2k). The only qualifying residue is D itself, which lies at or beyond 3r.
- **h≡1 mod 3, h≥4**: take D=2^(2k)+2. The only submask of residue 1 is 2^(2k), which lies at or beyond 3r because h−1≥3.

Thus every alternative fixed length has infinitely many widths where the apex forgets every choice, even though the whole third row can distinguish them. This separates the role of *length* (which variable survives the Pascal window) from that of the *last bit* (which shifts the surviving apex and changes the prime wheel, as in [Heraclitus's exact collar costs](https://github.com/eliottcassidy2000/math/blob/c15bffa0f4a1e9e73ebd536c5eb99b63ba2b0c34/research/heraclitus-gilbreath-tiled-apex-collars-exact-active-phase-loss.md)). It is a carrier theorem, not a statement that all widths or collars are realized by consecutive primes.
