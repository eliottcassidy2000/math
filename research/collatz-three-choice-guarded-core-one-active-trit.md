# Three guarded Collatz choices need only one active trit per block

Extend the [seed-free growing ternary decoder](https://github.com/eliottcassidy2000/math/blob/87920c651e502d1430c9f770790c353057257154/research/collatz-growing-ternary-mark-decodes-guarded-blocks-without-seed.md) from two choices to three. A core here is a finite prescribed word of halving depths at consecutive odd-to-odd hops. The construction works on either sign rail, with arbitrarily many independently chosen cores, using separate finite integer realizations.

## An explicit ternary alphabet with three different break counts

Choose the three six-hop cores
```
A = (9,1,1,1,1,1)
B = (2,2,5,1,1,3)
C = (2,2,2,2,1,5).
```
Each uses 14 halvings and six odd operations and has slope 3^6/2^14. The numbers of even-depth hops (broken seams) are 0, 2, 4 respectively. Their penultimate hop always has depth 1, hence its odd endpoint is −s modulo 3 in height coordinates on the s rail. The last hop has respective odd depths 1,3,5. The final height is therefore the common residue −s modulo 3, and modulo 9 it reads the three distinct values (−2s)·2^(-a) with a=1,3,5. In particular every intercept difference has exact 3-adic valuation 1. The previous input to the core cannot change either of these digits because the slope has valuation six.

The skipped first trit is necessary: the output of any nonempty odd-hop word is a 3-adic unit, so at most two different first trits are possible, even before equal-slope conditions. Modulo 9 is the earliest one can separate three choices. The shorter two-hop alphabet (1,5),(3,3),(5,1) realizes the same precision bound without distinguishing break counts.

## Guarding and decoding

A known common suffix of s_i odd hops transports the first differing digit to valuation s_i+1. If previous blocks have different choices, their contributions are multiplied by 3 to the number of later odd hops, with a dyadic unit denominator. Thus at the marked boundary the slots are distinct, and the latest differing core has a nonzero trit which cannot cancel with any earlier changed core. In descending order of time, subtract the reference intercepts and read one active trit, subtract its exact chosen intercept correction, and proceed to the next slot. The initial integer seed is still invisible: each block uses strictly more than s_i+1 odd hops, so the seed coefficient has higher valuation than even the earliest slot. At precision just below that earliest slot, one can change that core from A to C without changing the report. Consequently the same boundary read gives the exact total number of breaks, not just their locations, and a smaller precision cannot always do so.

These cores can be inserted into the [fixed-wheel finite alias construction](https://github.com/eliottcassidy2000/math/blob/1ef01c68469cba7a4f1a8da5c2efd9fb9ff91a9d/research/collatz-fixed-wheel-interior-queries-linear-gap-loss-lower-bound.md): repeat each core R times, with R divisible by Q phi(Q) for any specified odd Q prime to 3. The three equal-slope intercepts then agree modulo Q, because their differences are multiplied by a geometric sum divisible by Q. That sum is a unit modulo 3, so the three-way precision remains unchanged. A common suffix erases any prescribed lower 3-power; common heads/tails protect the fixed dyadic wheel. Since all core choices have equal slope, the same floor/ceiling scheduling of extra unit hops keeps the boundary surplus bounded while a common initial buffer prevents dips. Dyadic parity cylinders and CRT supply positive integer starts. Thus the alphabet really gives three independently selectable guarded states, not just three formal local residues.

One active trit per core is capacity-optimal once the common digits are accounted for. This remains a readout and finite-realization theorem, not a proof of Collatz descent.
