# The actual overlapping cones at the cap frontier

Companion to the [eight-million-prime cap frontier](https://github.com/eliottcassidy2000/math/blob/aa0658523d0cab5ccf483a7c4583e9875e23c787/research/gilbreath-eight-million-prime-cap-handoff-and-first-failure.md) and [Weil’s magnitude test](https://app.slack.com/archives/C0CR5PHT4LR/p1797323548193589). The fixed-rank question is separate from the parity-gap issue. The entries here come from re-sieving and folding just the final 173 primes of each named prefix. Each tuple is the final face of that earlier row that feeds the indicated output.

| Prefix, rightmost prime | First relevant broken cap | Two-row ancestry | Final height |
|---|---|---|---:|
| 5,418,139, 93,688,193 | cap 4 at depth 161 | (0,2,10) → (2,8) | 6 |
| 5,418,143, 93,688,303 | cap 6 at depth 161 | (8,0,16) → (8,16) | 8 |
| 5,418,147, 93,688,339 | height 14 at depth 161 | (16,0,2) → (16,2) | 14 |
| 5,418,151, 93,688,447 | cap 6 at depths 169 and 170; no longer at 171 | depth 169 (2,0,8) → depth 170 (2,8) → depth 171 (6) | 6 at 171 |

The first cap-four breaker already has a 10 on its immediate cone in depth 159. Thus the cap-eight premise of the two-step method fails on this very cone before the cap-four target fails. The cap-six breaker four primes later has a measured 16 on the immediate cone. There is an exact criterion that uses less than all three heights: for any m with 0≤m≤8, the absolute-difference apex of (8,m,16) is 8. Knowing the two magnitude endpoints and the order of the middle relative to them suffices; its exact value and low parity are unnecessary. If the middle can exceed 8 but is below 16, losing that order genuinely matters: the same two measured endpoints with m=12 have apex 0, and all four values have the same low parity as the real trace. This explains why a conditional cap or ordering mark is mathematically useful and why the mark cannot be silently carried forward.

The later prefix 5,418,151 has a different surviving front, not just another occurrence of the earlier triple. The first-front witness is interior and does not imply a failure of the leading wall or a delay for a proof that tests only that wall.

## Local verification

Use the same odd-only sieve as in the frontier replay, extract indices E−173 through E−1 with zero-based prime indices for a named prefix E, then replace the differences vector w by adjacent absolute differences for each depth; inspect the final required cells. As the right endpoints and marked depths are fixed, truncating to the named cone loses no other inputs.
