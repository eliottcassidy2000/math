# Exactly eight hot gap words at ordinary cap six

This completes the exceptional branch of [Littlewood's mixed-parity gate](https://github.com/eliottcassidy2000/math/blob/5cff71836d26a66dc656e65fb93bf61388ea1f9a/research/littlewood-gilbreath-cap-three-pascal-carry-and-prime-gate.md). Take a window of at least two ordinary gaps between genuine consecutive primes, beginning at a prime greater than 5, with all gaps at most 6. Here an apex is the final entry of the **half-gap** absolute-difference triangle.

**Classification.** An apex greater than one is always exactly two. It occurs precisely on a window with ordinary gap word 6^a 2 6^b, where a,b≤3, a+b≥1, and a and b have no shared binary one-bit. Exactly eight distinct gap words meet these conditions, and all eight occur on genuine consecutive primes. In particular every cap-six window with five or more gaps is cold (apex at most one); four gaps is sharp.

**Proof.** Mixed words involving a 4 are binary by Littlewood's theorem; an all-4 word of width at least two gives zero. On the remaining words the prime residues mod 6 are 1 or 5; a 6 keeps this residue and a 2 must take 5 to 1. Thus there is at most one 2. If absent, the word is constant and the apex is zero. Otherwise the two runs of sixes have at most three gaps each because five equally spaced prime sites of step six would include a multiple of 5 larger than 5.

For the half-gap tape, the all-3 background has one site lowered to 1. The first difference row is exactly the same as on twice a unit pulse at index a. Every later difference acts as XOR on {0,2} and keeps the integer scale. Thus the apex is 2 if binomial(a+b,a) is odd and zero otherwise. Lucas gives the stated disjoint-bit test. Because a,b≤3, disjointness forces a+b≤3, proving the uniform cutoff.

Exact first witnesses from a sieve through one million, with a separate list check on every integer between endpoints:

    (a,b)  consecutive primes
    (0,1)  29,31,37
    (1,0)  23,29,31
    (0,2)  149,151,157,163
    (2,0)  47,53,59,61
    (0,3)  3299,3301,3307,3313,3319
    (1,2)  593,599,601,607,613
    (2,1)  47,53,59,61,67
    (3,0)  251,257,263,269,271

The length obstruction is a retained prime relation: the mod-six class does not allow a second gap of size 2 without returning via a 4. The Pascal contact decides the exact exceptional heights, and the mod-five wheel caps their actual depth. This proves no estimate for the wall at the prime 2 or for a window containing a gap larger than six.
