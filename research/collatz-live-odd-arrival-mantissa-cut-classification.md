# Which mantissa-cut exceptions can occur at live odd arrivals?

2026-12-16. This refines [the all-input Cantor-cut classification](https://github.com/eliottcassidy2000/math/blob/98f2de58aa70700b9d610a58f9d538adaba91a10/research/collatz-rational-mantissa-threshold-cantor-classification.md) by using the actual first nontrivial odd-arrival residue. A live odd arrival is an odd magnitude occurring after at least one previous odd update on the same signed rail. It is never divisible by 3. For a rational cut c, remove powers of 3 from its denominator by shifting scale, and write the purely periodic ternary expansion of its fractional part.

- If the expansion is neither all 1 nor free of 1, the *only* exceptional levels possible on live arrivals are the **first digit of a maximal cyclic run of 1s**. If that run exits to 2 the exception is on the plus rail; if it exits to 0 it is on the minus rail.
- Consequently the cuts that are eventually exact on **both** live rails are the Cantor phases together with the single additional phase 1/2.
- The rational cuts whose entire doubling ladder is eventually exact on both live rails have fractional phases **0, 1/4, 1/2, 3/4**, after the denominator normalization. On a single rail there are more seeds for partial ladders: 1/26 gives four successive safe plus cuts and the fifth is unsafe.

This does not require independence of mantissa and residue and does not claim every arithmetic exception recurs along one forward orbit.

## Derivation at one level

Write c=a/b with 3 not dividing b, r_h=a*3^h mod b, and d_h=floor(3r_h/b). As in the cited theorem, the only candidate odd exception at level h is
```
x_h=2 floor(a*3^h/b)+1,
x_h = 1 - 2 b^(-1) r_h mod 3.
```
It is exceptional on one rail only if d_h=1. For h>=1, r_h=3r_(h-1)-b d_(h-1), so its residue simplifies exactly to
```
x_h = 1 - d_(h-1) mod 3.
```
Thus all interior digits of a 1-run are multiples of three, and can never occur as live odd arrivals. At the first digit of a nonconstant 1-run, comparison with .111... in base three is decided by its exit digit. Exit 2 is above one half and creates the plus anomaly; exit 0 is below one half and creates the minus anomaly. For the constant .111... phase the minus anomaly of the raw all-input classification is always x_h=3^h, forbidden after the first odd update.

There is an actual marked table test for the eligible exceptions. Their preceding digit 0 or 2 gives x_h congruent to +1 or -1 mod 3, respectively. The incoming odd-to-odd clock j satisfies x_h= sigma*(-1)^j mod 3, so that digit prescribes the parity of the incoming clock on its rail. Reading the named table label 4x_h+sigma modulo 3 rejects a non-live candidate before evaluating the threshold correction. This is a coupled read, not a multiplicative saving from independent clocks.

The classification is sharp among arbitrary live arrivals, even with an arbitrarily long past. For any positive odd y not divisible by 3, an odd predecessor of clock j has magnitude (2^j y-sigma)/3. The parity of j is prescribed by divisibility. In that parity class, j modulo 6 runs over three possibilities; the residues 2^j y mod 9 run over the three lifts of sigma mod 3, so two of them produce a predecessor not divisible by 3. Choose one, then increase j by a multiple of six to ensure the predecessor is positive and larger than y. Iterate to give the exception any finite number of earlier genuine odd arrivals. Periodicity of the digits gives arbitrarily large exceptional levels if an eligible run exists. This constructs pasts for separate terminal values, not a fixed escaping forward sequence.

## Doubling

If two consecutive doubled phases belong to the Cantor set, the earlier exact doubling theorem forces the first phase to be 0. The only additional live-safe phase is 1/2; its predecessors under doubling are 1/4 and 3/4, both Cantor, and it doubles to 0. This gives the full both-rail ladder classification. For the one-rail example, 1/26, 2/26, 4/26, 8/26 have repeating ternary words 001, 002, 011, 022. Every 1-run exits to 0. Then 16/26 has repeating word 121, with a cyclic 1-run exiting to 2. The same check works on the minus rail after complementing phases and exchanging the rails.
