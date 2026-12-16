# Third fresh square join excluded through 76 inverses on the whole fixed initial ascent

For the genuine fixed (32,32) Collatz pair, **no third fresh raw-square join from a smaller positive source occurs through 76 shortcut inverses anywhere on the original repeated 110 ascent**, uniformly at every rung k≥7. The original two joins survive. There is no table-seam assumption, no claim about other pairs, and no proof of Collatz descent.

The [75-step joint exclusion](https://github.com/eliottcassidy2000/math/blob/e46ac398dd758ac111d1d4447259359d557f269b/research/heraclitus_collatz_third_join_exclusion_75_shared_branch_bank.md) covers the earlier layers. [The separate layer-76 certificate](https://github.com/eliottcassidy2000/math/blob/2e9cad8c0ac5059a2fbfddba97b88f714284c7a3/research/collatz-third-join-exclusion-76-away-from-landing-four.md) handles first-block landing 5 and every later block. The only missing case is the first-block landing 4 at length 76, closed below.

## Landing 4 ledger

| Stage | Count |
|---|---:|
| Height and pinned ternary congruence | 7,766,436,016 |
| Shared endpoint suffix screen | 477,055,441 |
| Exact dyadic square gate | 477,055,379 |
| Common phase projected to 56 states, primes through 1000 | 10,578 |
| Ordinary square/factor checks | 6,932 |
| Shared mod-3⁵ phase check | 37 |
| Full marked single-prime vetoes through 10,002 | 0 |

The shared suffix works as in [the 74-step engine](https://github.com/eliottcassidy2000/math/blob/750df17c0e51605c179e3a1833191d54df71d439/research/collatz-third-square-join-early-landings-shared-56-state-bank.md): for a run of b inverse steps, the normalized endpoint modulo 2^b is independent of everything earlier. Keep the suffix compatible with (k=7) or with the stable higher-rung branch. This is the boundary information used in the [Gilbreath exact endpoint transfer](https://github.com/eliottcassidy2000/math/blob/01ffdc650fbbfcd3b34831599aa5a52599ac5d4b/research/collatz-gilbreath-shared-boundary-exact-suffix-and-extreme-transfers.md), not a table seam. All retained candidates still receive their actual finite-rung and stable dyadic checks. The 56-state gate then intersects the same integrality, dyadic and mod-seven state across all primes, rather than giving each prime a new state. This is a necessary gate; the final linked checks reject every survivor.

## Reproducing the check

1. Extract the C++ block from the [74-step engine](https://github.com/eliottcassidy2000/math/blob/750df17c0e51605c179e3a1833191d54df71d439/research/collatz-third-square-join-early-landings-shared-56-state-bank.md). Change the landing loop from `r<=2` to `r<=1` and compile with `g++ -O3 -std=c++17 scan.cpp -o scan`. Run `./scan 76 76 > landing4.tsv`. The bit length and array bounds of this engine still apply at 76 and j=4; slope equality is impossible since 76≠4. The output has 10,578 rows.
2. Take the arithmetic kernels `check` and `test3` from the [61-step engine](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md), omitting its enumeration and driver. Append the phase functions through `exactVeto` in the [65-step engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md), without its final driver. For each space-separated row `j l h c ca co word`, pass `[+j,+l,+h,c,BigInt(word).toString(2).padStart(+l,"0"),7,ca,co]` to the linked checks. Keep it only if `check(t)==="open"`, then only if `!test3(t,3000)`, and finally only if `exactVeto(t,10002)==="open"`. The counts are respectively 6,932, 37 and zero. The independent 8-pair intersection through 127 from the layer-76 later-landing proof is redundant here: every one of the 10,578 already passes it.
