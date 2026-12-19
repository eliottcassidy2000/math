# Exact first-run classification of the exceptional cross-sign lift

Fix magnitude 0<u<1. Consider a nonidentity positive-bias ratio with first visible rank zero, represented by words x (numerator) and y (denominator). By reciprocal symmetry assume the numerator's first bit is at R and the denominator's first bit at s>R, allowing s=∞ if y is empty. These positions are directly visible at rank zero.

**For finite s, the same ratio is possible at negative bias −u exactly in the following cases.**
1. x is the all-ones ray from R, and y's initial run from s has length one or is an all-ones ray.
2. x has no other occupied bit through s, and y is the all-ones ray from s. The bits of x beyond s are arbitrary.
3. x has no other occupied bit through s, and y's initial run from s has finite length L≥1. Then x's bits at s+1,…,s+L−1 are all set, its bit at s+L is zero, and x and y agree thereafter.

If s=∞, only the singleton x at R and the all-ones ray x from R work. In particular at least one of the two positive-address words or two negative-address words must be an all-ones ray, sharpening the [finite-address obstruction](https://github.com/eliottcassidy2000/math/blob/22ba013ae446ed11fe614475ebafbbb4566e2546/research/gilbreath-finite-signed-bias-count-terminal-obstruction.md).

## The two spill diagonals

Represent each occupied entry at site r with rank j on diagonal d=r−j, the number of earlier zeros in that word. The support of a single word on any fixed diagonal is a consecutive run, possibly empty or infinite: one increments r and j together on an occupied step, while a zero strictly increases the diagonal of every later occupied bit. In particular the diagonal of its first occupied site contains exactly its first consecutive run. 

Apply the [involutive rank-zero transform](https://github.com/eliottcassidy2000/math/blob/8c9009d691e83e385be10278e60723e382aed733/research/gilbreath-infinite-phase-ratio-sign-independent-rank-zero.md) to the positive ledger to get the putative negative **native** ledger. Beyond the starting sites this subtracts the ray d=R and adds the ray d=s, leaving every other diagonal untouched; at the starting sites it flips the rank-zero signs. Its rank-zero read forces the negative denominator to start at R and the negative numerator to start at s. 

On d=R there is no positive y contribution. The output is a negative entry at R and at all sites beyond the initial run of x, with a hole at each other site of that run. Thus the resulting negative support can be a consecutive run from R only if x's first run has length one or infinity.

If x is an all-ones ray, on d=s the only old contribution comes from y. The output is a plus at s and a plus after the end of the initial run of y, so that run must also have length one or infinity. If y is a ray, singleton negative numerator s and singleton negative denominator R realize the transformed ledger. If y's initial run has length one, take the negative numerator to be the ray from s, and its denominator to be the singleton at R followed by the bits of y strictly beyond s. Their ranks there agree with those of y, so they match the untouched negative entries.

If x's first run has length one, the negative denominator is the all-ones ray from R. All positive entries from x strictly between R and s must be absent because the negative numerator has not yet started and y has not begun either. At s itself any later occupied bit of x would have rank 1 and would coexist with the required positive rank-zero entry, so x also cannot be set there. If y is a ray, use the negative denominator ray and put a bit at s followed by the later x bits in the negative numerator; those later ranks match.

If y has finite initial run length L, its complementary plus tail on d=s forces the negative numerator to be a full ray from s: it starts at s and has infinitely many entries on that diagonal. To fill its gap at s+1,…,s+L−1 exactly once, x must occupy those sites on d=s, and x must not overlap the complementary ray, hence is zero at s+L. At s+L both positive words are at an equal rank L and have a common zero. Every subsequent visible entry would be on a higher diagonal, absent from both negative rays. Thus the two positive tails must agree, which also suffices. If y is empty, the negative numerator cannot start (rank zero never has a plus), so the same diagonal-R argument leaves only the singleton and ray cases, with no permissible later factors after an isolated first bit.

## Archive transfers

The [Ferrers block quotient](https://github.com/eliottcassidy2000/math/blob/93dfdceb0b68fc8b4d8d87f47360900e3a1432e9/research/gilbreath-phase-ratio-exact-positive-bias-ferrers-equivalence.md) preserves occupied rank. The [dyadic Collatz rung chart](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) suggests taking a coordinate transverse to depth; here it is the number of earlier zeros. The [marked projective collar](https://github.com/eliottcassidy2000/math/commit/fcb2395559fbe694e7295a2700a6a76f188f401f) suggests recovering the seam from its boundary before gluing. Here two infinite diagonals, not a point collision, control the exceptional sign lift.
