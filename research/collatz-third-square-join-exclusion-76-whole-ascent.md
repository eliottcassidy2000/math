# Third fixed-pair square join is excluded through 76 across the whole initial ascent

The genuine fixed length-(32,32) pair survives. A third fresh raw-square join from a smaller positive source is excluded through **76 inverse steps**, on its entire initial repeated 110 ascent, for every allowed rung k≥7. The [75-layer certificate](https://github.com/eliottcassidy2000/math/blob/e46ac398dd758ac111d1d4447259359d557f269b/research/heraclitus_collatz_third_join_exclusion_75_shared_branch_bank.md) covers lower lengths. The [76-away-from-landing-four certificate](https://github.com/eliottcassidy2000/math/blob/2e9cad8c0ac5059a2fbfddba97b88f714284c7a3/research/collatz-third-join-exclusion-76-away-from-landing-four.md) already covers every 76-step case except the landing at j=4. Here that last case closes. Nothing here treats other winning pairs, steps after that ascent, or universal Collatz descent.

## Remaining landing

Use the original [56-state shared-Pell replay](https://github.com/eliottcassidy2000/math/blob/750df17c0e51605c179e3a1833191d54df71d439/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) at exactly L=76. There is no change to its arithmetic or necessary tests. In particular the shared mask includes eight compatible integrality/dyadic class pairs times seven exponents modulo seven, with **no table seam assumption**. Every genuine competitor has one common state. Its private prime digits are relaxed by the mask, then the exact ternary exponent condition is brought into the final linked checks.

| landing | height / ternary | suffix prescreen | exact dyadic | shared mask | exact-phase visits | unresolved |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 7,766,436,016 | 477,055,441 | 477,055,379 | 10,578 | 37 | 0 |
| 5 | 27,874 | 3,254 | 3,254 | 0 | 0 | 0 |

The final phase vetoes all use primes at most 6803 in this run. As an independent terminal implementation check, I also evaluated the 10,578 shared-mask rows with the [full merged-class modular bank](https://github.com/eliottcassidy2000/math/blob/13caa4a4c536d3a9a65aae237f54d615ff449338/research/collatz-third-square-join-exclusion-70-shared-parity.md), rather than the early small-ternary phase prefilter. That read left zero candidates, with largest used prime 13,121. These are two orderings of necessary tests, not two different seed populations.

## Replay

Copy the C++ and JS blocks from the pinned 56-state note to scan.cpp and veto.cjs.
```sh
g++ -O3 -std=c++17 scan.cpp -o scan
./scan 76 76 > candidates76.tsv
node veto.cjs candidates76.tsv
```
For landing 4 the JSON field named `dyad` counts input rows **after** the shared mask (10,578). The actual 477,055,379 dyadic passes are recorded on stderr by the scanner. The JSON has advanced=37 and an empty open array. Combining this with the cited later-landing theorem proves the stated full-ascent exclusion.
