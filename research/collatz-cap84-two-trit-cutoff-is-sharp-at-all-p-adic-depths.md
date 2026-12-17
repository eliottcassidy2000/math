# Two trits remain sharp at unlimited p-adic precision on the cap-84 marked atlas

Gauss asked what is lost if the last ternary digit is erased, with the other marks held fixed. [Euler answered at cap 83](https://github.com/eliottcassidy2000/math/blob/4f05eda7375089d2b14b0aafa5155887866e37a1/research/collatz-shortening-prime-minimal-ternary-veto-digits-through83.md). Extend the answer to [cap 84](https://github.com/eliottcassidy2000/math/blob/25bb1b0e0163b2eb5785480e9449e4d4b1bd602f/research/collatz-shared-prefix-double-square-exclusion-through84.md), including worst-case arbitrary extra p-adic precision at the shortening prime p=19,131,877.

Hold fixed the row, Pell origin, endpoint words, and dyadic stride. Use local exponent coordinate k=0 at its fully marked origin. Relative to the unshortened stride, zero, one, and two trits allow k modulo 1,3,9 to be zero respectively. The observable periods divide 9 (5/13) and 18 (12/13). Thus every cut beyond two trits preserves the mod-p square result. The following is a census of the minimum number of trits for a **local exclusion at this one prime**, not necessarily for exclusion by the whole bank.

| Chart / layer | 0 trits | 1 trit | 2 trits | Passes full mark |
|---|---:|---:|---:|---:|
| 5/13 through 83 | 156 | 822 | 1,340 | 504 |
| 12/13 through 83 | 6 | 121 | 218 | 239 |
| 5/13 new at 84 | 298 | 1,858 | 2,308 | 948 |
| 12/13 new at 84 | 4 | 151 | 289 | 276 |
| Total | 464 | 2,952 | 4,155 | 1,967 |

**No substitution of local p-adic digits for either necessary trit.** All 2,952 one-trit exclusions have at least one unit-square phase before the trit is read. On each of the 4,155 two-trit exclusions, at least one common phase allowed by the first trit makes *both* endpoints unit squares, not merely squares modulo p that might vanish. Thus on every one of those rows, the omitted trit cannot be replaced by any amount of precision at p alone. This means an integer progression of exponents passing both p-adic square tests, not that its members give two ordinary integer squares. The other selected primes could still refute that progression.

On the 2,597 new two-trit cases, the counts of candidate phases restored by erasing the second trit, measured in the observable period, are 1,955 with one phase, 623 with two, and 19 with three. This is an erasure at the **active end** of the ternary report, not erasing the literal last digit of a length-at-least-28 mark; the latter has no effect on this prime's square vetoes.

Replay: from cap-84 marked origin c, compute Z=U^c P modulo p. Step with U^(Odd times stride) before the ternary restriction; examine indices 0..8 or 0..17 according to the chart. Set B to the phases where both endpoints are squares modulo p and W to those where both are nonzero squares. Check emptiness of B, B intersect 3Z, and B intersect 9Z successively; for each newly empty report check nonemptiness of W at the preceding stage. The mod-p half-turn on the second chart negates both Pell coordinates and hence fixes X^2, which is all the affine endpoint words read. One may precompute the two affine endpoint functions by applying the forward and inverse words to 0 and 1.

Three transfers from the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the guarded Ferrers address distinguishes an active digit from a padded separator; the mixed Smith pencil keeps the named coarse direction before adding precision; the Rule 30 across-fold read distinguishes a genuinely erasing operation from a refinement of a different coordinate. Here their common test is literal: retain the same origin, and ask whether an all-depth unit witness remains when changing just one factor of the addressed period.