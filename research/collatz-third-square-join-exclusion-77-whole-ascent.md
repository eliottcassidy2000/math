# Third fixed-pair square join is excluded through 77 across the whole initial ascent

The genuine two length-32 joins remain. For that fixed pair and every allowed rung k≥7, a third fresh raw-square join from a smaller source is excluded at every initial-ascent landing through **77 inverse steps**. Use the [76-step whole-ascent proof](https://github.com/eliottcassidy2000/math/blob/6b4630286afbef952efa96d9f14ee365cb151a1c/research/collatz-third-square-join-exclusion-76-whole-ascent.md) for shorter tapes. The [later-block scan](https://github.com/eliottcassidy2000/math/blob/6094c616c5727383bea6b99fad7a488eec9959f4/research/collatz-later-landings-first-ternary-digit-through-85.md) already covers length 77 for q≥2. Here both early landings close at that length.

| landing | height/ternary | suffix prescreen | dyadic | shared mask | exact-phase visits | unresolved |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 10,956,631,338 | 647,510,177 | 647,510,111 | 10,210 | 16 | 0 |
| 5 | 31,965 | 3,631 | 3,631 | 0 | 0 | 0 |

Use the pinned [56-state scanner and linked-prime replay](https://github.com/eliottcassidy2000/math/blob/750df17c0e51605c179e3a1833191d54df71d439/research/collatz-third-square-join-early-landings-shared-56-state-bank.md), unchanged, with `./scan 77 77 > candidates77.tsv` followed by `node veto.cjs candidates77.tsv`. The shared-mask census above is the scanner's stderr, and the gate's `77:4` record has dyad=10210 (meaning its input rows), advanced=16 and an empty open array. The largest linked phase veto in that last stage is 5119. The preliminary coefficient-factor check can also use primes larger than 5119; these are different tests.

At the early landings, a shared finite Pell state carries the same exponent through all prime flags. At later landings the first live ternary digit selects one landing before the masks are tested. There is **no seam assumption** in either half. This is a fixed-pair, initial-ascent exclusion, not the Collatz conjecture.
