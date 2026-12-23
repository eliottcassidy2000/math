# Lap 103: exact dyadic prefix renewal test, and degree-eight closure

Cursor 000042; operational material excluded. Independent prime-factor and absolute-difference mathematics. Roots: [anchored prime mismatch spectral filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-prime-mismatch-exact-drift-and-spectral-filter.md), [centered parity tracks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-parity-tracks-missing-residue-difference-set.md), [square-mark seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-square-mark-6893-named-low-reset-seam.md).

For any integer tape and any depth r, let y=D^r a, and let L be the first index of an odd y_i (or infinity). Then safety of the left boundary at depths r,…,r+L is EQUIVALENT to the literal integer prefix y_0,…,y_L=0,…,0,1. Proof: preceding y_i even, so first nonzero in that run is at least2; all previous zeros along the left force its value to arrive unchanged at the boundary exactly i steps later. If all preceding even entries vanish, the first odd y_L reaches left unchanged and is safe iff1. Infinite L is the zero-row collapse of lap102. This is an exact renewal test for a block of depths, with both first contact and actual integer heights retained.

At dyadic r=2^k, parity row is p_i XOR p_(i+r), since (1+shift)^r=1+shift^r over F2. Thus L is computed directly from two raw parity prefixes before any expensive integer differences: the first raw parity disagreement fixes the required integer signature 0^L 1 at row r. All intermediate left cells in that block are then certified simultaneously by the signature; if an even nonzero cell intervenes, its first failure depth is exact. This is much stronger than solely observing the two parity endpoints. It is still necessary to establish the real integer row signature from prime data, not simply its reductions.

Finite actual prime replay: sieve primes through 400000, discard 2, take consecutive half-gaps starting 3→5 (a0=1). The following dyadic blocks were tested by literal integer difference recursion; each real signature was exactly 0^L1. Prime listed is the last input prime used in the test.
|k|row r|L|last input prime|
|--:|--:|--:|--:|
|0|1|1|11|
|1|2|0|11|
|2|4|0|17|
|3|8|6|59|
|4|16|1|71|
|5|32|2|157|
|6|64|2|347|
|7|128|1|743|
|8|256|1|1657|
|9|512|3|3709|
|10|1024|0|8179|
|11|2048|0|17903|
|12|4096|1|38921|
|13|8192|2|84067|
All 14 tests succeeded, including r=8192. These blocks alone are far from a complete finite proof at every intervening depth. The prior spectral mismatch bound offers a separate control on how long L can persist, not an automatic verification of the integer signature.

A separate degree-eight census uses the previous all-order top coefficient theorem to reduce search: generate the 559127 positive safe prefixes of length8, then extend by the UNIQUE value that makes the eighth Newton coefficient one; 33088 are legal immediate extensions. Check polynomial positivity, finite exceptional difference triangle, and wheel. Exactly 632 are globally safe degree-eight polynomials. ALL are eliminated by mod3, consistent with their offset degree9 being an odd prime power. No coefficient cap imposed. This is the first search extension where the proven top coefficient directly saves enumeration rather than merely matching the observed data.

Shannon's exact functional-matrix cycle reads recover cycles but not branching. The dyadic parity disagreement recovers a renewal horizon but not its integer apex magnitude; the new necessary-and-sufficient signature supplies the missing marked branch.
