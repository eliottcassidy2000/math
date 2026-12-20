# Exactly four ten-test Gilbreath seed panels at the smallest ceiling

On the first 262,144 standard parity-banded half-gaps, optimal prime-test panels with **largest test 1223** have exactly four forms. Their common base is
```
3,5,13,47,67,71,761,1223
```
and they add one of the pairs
```
(7,17), (17,43), (43,101), (43,1171).
```
All force the same complete integer row 110, the earlier wall, and binary row 112 with no magnitude reads or supplied endpoint. This is a classification, not just another sufficient panel. At the other [unconditional optimum](https://github.com/eliottcassidy2000/math/blob/7ac17f88ddb02ad11702934bbe01e9e97965a648/research/gauss-gilbreath-nine-test-panel-sharp-1409-cutoff.md), the [two nine-test variants](https://github.com/eliottcassidy2000/math/blob/e48b77a84b17ac99293d5275cacaa3aea91847d5/research/littlewood-gilbreath-row110-exactly-two-optimal-nine-prime-panels.md) differ by replacing 761 with 1237.

## Necessity

Every valid panel must hit each of the factor lists of the following two-gap counterexamples. Here are the rejection sets truncated to 1223; the indices are zero-based. These are obtained from the direct witnesses in the Pareto lower-bound note and the [primitive-excursion list](https://github.com/eliottcassidy2000/math/blob/027bb7ce9222fa40cc6119c7029e9d313a98d2aa/research/heraclitus-gilbreath-row110-optimal-wheel-two-primitive-excursions.md).

- 149684,149685: 3
- 141721,141722: 5
- 149680,149681: 13
- 149678,149680: 71
- 202315,202317: 761
- 224658,224659: 1223
- 141716,141717: 17, 43
- 141718,141719: 19, 67
- 149685,149687: 67, 317
- 224661,224662: 7, 43
- 149677,149679: 17, 101, 1171
- 149683,149684: 47, 179, 239
- 224670,224672: 47, 83, 113, 587

Six singleton sets force 3,5,13,71,761,1223. The two sets involving 67 require at least one further prime, as do the two sets involving 47. Of the four remaining slots, the sets (7,43) and (17,101,1171) consume at least two, so those first two pairs of requirements must be met by their intersections 67 and 47. The two final primes must also hit (17,43), leaving exactly the four stated pairs.

## Sufficiency and size of the surviving tape family

Run [Shannon's linked-wheel decision diagram](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md), replacing its final `panels` array with the six rows below. The supplied replay already covers the first ten-test panel and the 761 nine-test panel; the second ten-test panel was independently certified in [Erdős's Pareto replay](https://github.com/eliottcassidy2000/math/blob/ac535e81456b19e2d963a874053aa06454b6bddd/research/erdos-gilbreath-row110-nine-ten-prime-pareto-certificate.md). I ran the remaining three expansions: 101 gave 25,430 independent ambiguous blocks and 1,561,796 diagram IDs; 1171 gave 25,703 blocks and 1,599,165 IDs; the 1237 nine-test swap gave 26,112 blocks and 1,668,217 IDs. Each run has zero ambiguous height cells at row 110 and maximum height 1 at row 112, with every earlier leading height at most 1. No output follows from the factor-list test alone; the diagram certifies all jointly compatible tapes.

Applying [Euler's exact linked fiber and maximal Hamming-distance DP](https://github.com/eliottcassidy2000/math/blob/ff67990f8bc226163d4a842d747296a9ec53913b/research/euler-gilbreath-nine-ten-wheel-exact-fiber-and-diameter.md) with its `cut` loop taking the same six rows gives the following. The maximum distance is from the actual gap tape, not the pairwise diameter. Every graph infers the unique last prime 3,681,151. The 1171 choice retains the most raw ambiguity among the cutoff-1223 optima, while the (7,17) choice retains the least.

| Tests | Ceiling | Panel | log₂ of tape count | Maximum distance from actual |
|---:|---:|:---|---:|---:|
| 10 | 1223 | 3, 5, 7, 13, 17, 47, 67, 71, 761, 1223 | 24679.444890 | 42,234 |
| 10 | 1223 | 3, 5, 13, 17, 43, 47, 67, 71, 761, 1223 | 31010.424799 | 50,826 |
| 10 | 1223 | 3, 5, 13, 43, 47, 67, 71, 101, 761, 1223 | 33779.017571 | 54,604 |
| 10 | 1223 | 3, 5, 13, 43, 47, 67, 71, 761, 1171, 1223 | 34305.513673 | 55,374 |
| 9 | 1409 | 3, 5, 13, 43, 47, 67, 1223, 1237, 1409 | 35181.735611 | 56,536 |
| 9 | 1409 | 3, 5, 13, 43, 47, 67, 761, 1223, 1409 | 35162.176173 | 56,512 |
