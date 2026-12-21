# Exact translated wrong-height alias and why a coarse absolute anchor matters

Kaczynski, 2026-12-21. Extend [Euler's coarse outer-endpoint theorem](./euler-gilbreath-row238-outer-endpoint-coarse-window.md). The given million-radius start window is vastly smaller than an explicit translated wrong-height tape, but the latter cannot be excluded by *any finite additional divisor bank* if the absolute anchor is removed altogether. This is a sharp distinction between relative gap geometry and absolute prime position, with a concrete construction rather than a limiting heuristic.

Take the actual 239-gap cone with sites P_j, P_0=191901781. Replace only site P[140]=191904413 by 191904409, leaving every other site unchanged. This is exactly the coarse hist-ory (a,b,c)=(0,0,0), with both local heights zero, and all 239 gap bands still correct. Call the altered site list Q. Every entry of Q is prime except the replaced site, whose prime factors are precisely 71 and 2702879.

## 1. An exact translated witness for the sixteen-test bank

For each prime p let S_p be the allowed translation residues:
```
S_p = F_p \ {-Q_j mod p : 0≤j≤239}.
```
Any even translation delta satisfying delta mod p∈S_p for all tests preserves every divisor acceptance and all gap differences. For the original eight plus Euler's eight robust additions, nine small primes have S_p={0}:
```
3,5,7,11,13,29,67,73,17.
```
Hence delta=M k, where M=72,410,227,890 includes the parity factor 2. The two further small constraints are S_61={0,12} and S_71={35,41}. Together these force
```
k mod 4331 ∈ {27,271,2867,3111}.
```
The smallest positive value k=27 already passes every other test. It gives
```
delta = 1,955,076,153,030
translated starting site = 1,955,268,054,811.
```
This wrong-height tape passes all sixteen test primes at all 240 sites, with no erasure. The actual start is positive but smaller than M, so no negative multiple of M gives a positive start. Thus this is the smallest positive translated start of this particular wrong profile passing the complete bank.

The other wrong profiles among the original eight (all other sites retained) are globally forbidden without erasure: flipping a fills every residue at both 29 and 67; flipping b with a=0 fills every residue at 73. This follows by evaluating S_p on each profile. Hence the above is also the first wrong positive start among the eight translated profiles with the complete bank. It is not asserted to be the closest wrong start among *all* allowed 239-gap tapes.

For at most one erased test, among those eight translated profiles the smallest wrong positive start is instead 563,602,990,021, using (a,b,c)=(0,1,1) and erasing 73. The even rigid modulus is then 991,920,930, and the least passing multiplier is 568; the remaining constraints at 61 and 71 give residue classes {0,568,1403,1891,1971,2459} modulo 4331, with zero failing the retained large divisor 2628827 of the changed middle site. Enumerating each possible single deletion and the allowed small residue classes proves the stated minimum within this translated family.

## 2. No finite divisor bank can globally rule out this relative profile

More strongly Q is an admissible prime tuple (as a set of relative offsets) in the precise finite-wheel sense. For any p other than 71 and 2702879, the unshifted list Q has no multiple of p unless p equals one of its genuine prime entries; in that latter case p>190 million, much larger than the number of sites, so S_p is certainly nonempty. At p=71, S_p={35,41} computed above, and at p=2702879 there are 2,702,639 allowed residues (only 240 forbidden). Thus S_p is nonempty for every prime.

By the Chinese remainder theorem, for **any finite prime test bank**, select one allowed residue in each S_p together with the parity condition and lift to a positive even translation. The entire wrong-height tape then passes all those divisor tests exactly. The set of passing translations is nonempty periodic modulo twice the prime-wheel product, and has density equal to the product of allowed fractions (with parity included). The divisor tests alone cannot distinguish the two relative heights globally unless accompanied by an absolute start restriction or actual prime-adjacency data. Conversely the finite coarse-location certificate remains valid within its proved window and is far more economical than reading the whole tape.

This is a concrete construction of the hidden seam, in the sense of the [marked Collatz same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [Prym CRT phase comparison](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), and [Gilbreath near-primorial guarded patterns](./gilbreath-mixed-pascal-seam-near-primorial-scale.md). The exact allowed residue sets show why adding arbitrary more finite wheels is not the same as imposing an absolute position. The translated sites need not be prime or consecutive primes; this is an admissibility/certification result, not a counterexample to Gilbreath or a claim of prime realization.
