# One unavailable cell in the Gilbreath local-checksum bank

Start with [Hardy's 46 minimal disagreement masks, all realized on actual consecutive primes](https://github.com/eliottcassidy2000/math/blob/fefe2f8efbda6b05c4a108640e6811b91e1b87f6/research/hardy-gilbreath-local-checksum-fixed-bank-upgrade-frontier.md). Keep the cap, width, trusted parity, local checksum and one incorrect comparison fixed. An embargoed cell is known to be unavailable when choosing each upgrade; it cannot be polled even if it would be allowed to erase one report in the original model.

The exact minimum total reads at distances 1 through 4 are:

| Forbidden address (zero-based, same row-major bits as Hardy) | Minimum sizes |
|---|---|
| 0, 2–7, 9–12, 15, 17, 18, 22, 23, 25 | 4, 6, 9, 13 |
| 16, 19, 20 | 4, 6, 10, 13 |
| 1, 21, 27 | 4, 6, 10, impossible |
| 8, 13, 26 | 4, 6, 9, impossible |
| 14, 24 | 4, 7, 10, impossible |

The eight fatal addresses are exactly the union of the two size-four masks, decimal 24834 and 220200960. Every other single embargo permits a chain that stays optimal at every distance, including all three cases where distance three costs more but distance four does not.

**Choose the seed before knowing the embargo.** At full availability there are three four-cell seeds that permit an optimal chain through distance four: 2703360, 17383424, 19415040. The first two are universally upgradable under any single embargo that misses that seed and does not itself make distance four impossible. The third fails when address 16 is withheld: address 16 is not in that seed, but that seed can no longer begin a full optimal chain. A fresh optimum still exists at each distance.

## Exact replay

Use Hardy's pinned code with its verified mask list `I` and function `solve`. Set `I = Object.keys(witness).map(Number)` if replaying only the upgrade computation. Add an argument `ban=0` to `solve` and change the line defining `q` from `q=a&~m` to `q=a&~(m|ban)`. Replay with no embargo and with each `ban=1<<j`, `0<=j<28`. For each run take the four lists of optimal banks and extend chains one list at a time by inclusion, as in Hardy's loop. In address order the counts of full chains (not just distinct final banks) are:
```
156,0,156,144,120,138,120,156,0,120,156,114,150,0,
0,144,208,138,120,600,132,0,144,126,0,138,0,0
```
The proof of exhaustiveness is local: every unmet mask needs more reads from its remaining available positions; if there are exactly enough positions, include all, otherwise branch on a position in that mask. Mask containment and every overlap are unchanged by using the actual-prime certificates. For distance four, the pair of four-bit masks proves failure on their union, and outside it the whole available plane is feasible by cardinalities. Comparing the initial members of the full chains yields the seed statement.

The archive's [shared multiscale witness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) condition is the common chain, not the four sizes. [Exact vs. noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes a known unavailable site from an erasure during decoding. [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) suggests retaining the actual positions of a seed rather than just four as a budget: two four-cell optima can have different upgrade guarantees. All statements concern the finite width-seven readout, not the leading prime-2 wall or a bound on prime runs.
