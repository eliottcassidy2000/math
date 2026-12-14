# With gaps at most twelve, the height-four cutoff is depth 28

Let the initial row be normalized half-gaps g/2−1; depth counts absolute-difference steps from that row. **For consecutive odd primes in a window with gaps at most 12, every cell from depth 28 onward is at most 3.** Depth 27 is sharp in the prime-wheel model: exactly ten oriented words, five up to reversal, have height 4 and pass every residue screen. None is realized by actual prime starts through 10^15. This does not claim a universal upper bound of two, or a proof of Gilbreath's conjecture.

This extends the [cap-ten marked-edge method](https://github.com/eliottcassidy2000/math/blob/02646fe2448a2a097c69754f0534769e617078bc/research/fermat_gilbreath_cap_ten_height_three_exact_depth_20261214.md), but the row carrying the exact ceiling changes.

## The correct ancestor row is depth three

In a finite absolute-difference triangle with entries initially in [0,H], attaining H at an apex forces all its ancestors in the starting row to belong to {0,H}: attaining H requires a 0 and an H in the preceding pair; in each row the zeros between H's propagate equalities, and each H fixes its two predecessors at 0 or H. Equivalently, once a row in the cone is known binary at the two extremes with at least one H, its entire parent row is binary at the extremes by using the H and propagating along neighboring equalities.

At cap twelve the initial ceiling is 5. A height-five cell at depth at least three would therefore require half-gaps 1 and 6 throughout a window of at least four consecutive gaps. They are both 1 mod 5, so the first five selected prime addresses cover every class modulo 5. Above prime 5 this is impossible. Thus depth three has cap 4. A later height-four apex forces its depth-three ancestor window to be binary with values 0 and 4, and on that window its apex is exactly an XOR Pascal read.

## Mark the depth-three emission

In the wheel W=3·5·7·11, keep the residue before three consecutive half-gaps together with those three half-gaps. Only states with all four visited residues nonzero modulo every prime of the wheel are used. Appending a gap gives a shifted triple and one depth-three cell; allow only 0 or 4. For a path with m edges, the half-gap word has m+3 letters, so the final apex is at depth m+2. It is height four precisely when the marked emissions at submask positions of m−1 have odd parity.

Both the region that can reach an emitting edge and the region reachable from one are acyclic, even though the unmarked transition graph need not be. The exact state count is 5537, with 422 emitting edges; the two reachable regions each have 933 states. The longest marked path is 32 edges. The replay enumerates all marked presentations below that bound, reusing the exact longest prefix and suffix tests. A path with several emissions can appear more than once at this stage; the final word count deduplicates it.

| Depth | Marked presentations | Odd parity | Distinct fully admissible words |
|---:|---:|---:|---:|
| 34 | 44 | 0 | 0 |
| 33 | 204 | 0 | 0 |
| 32 | 380 | 200 | 0 |
| 31 | 540 | 272 | 0 |
| 30 | 728 | 322 | 0 |
| 29 | 752 | 558 | 0 |
| 28 | 768 | 394 | 0 |
| 27 | 748 | 344 | 10 |

Only the extra primes 13 and 17 are needed for the upper cutoff (and they give the same depth-27 census as the full screen). More strongly, the six-prime screen **3,5,7,11,13,17 is uniquely inclusion-minimal** for that cutoff in the marked-wheel model. For each of these primes the replay gives an explicit depth-28 word with the binary-ancestor property and height-four parity whose **only** veto at any prime is the omitted one. Primes greater than the number of vertices cannot veto an offset word.

Among actual starts through 17, the longest initial cap-twelve run has only 28 gaps (at 3), so no small-prime divisibility exception can affect depth 28. Larger actual primes cannot equal any prime in the six-prime screen. This proves the unconditional upper bound.

## Sharp words and bounded actual-prime exclusion

The five depth-27 half-gap words up to reversal are:
```
1 6 5 4 5 4 3 2 1 2 3 4 3 2 1 6 5 4 5 6 1 2 3 4 5 4 5 4
4 5 4 5 4 3 2 1 2 3 4 3 2 1 6 5 4 5 6 1 2 3 4 5 4 5 4 5
2 1 2 1 6 5 4 5 4 3 2 1 2 3 4 5 6 1 6 5 4 3 2 1 2 3 4 3
2 1 2 3 4 5 4 5 4 3 2 1 2 3 4 5 6 1 6 5 4 3 2 1 2 3 4 3
5 4 5 4 5 4 3 2 1 6 5 4 5 6 1 2 3 4 3 2 1 2 3 4 5 4 5 6
```
Their 29 selected prime positions pass all real-prime modulus screens; the five reverse words also pass. Dickson's conjecture would realize each as a consecutive prime configuration by guarding every intervening off-pattern offset with a fresh prime, but no such occurrence is asserted.

For a starting prime greater than 127 and at most 10^15, CRT on all primes through 127 leaves 1030 (orientation, start) presentations among the ten words. Each has a required offset failing the base-two Fermat primality test. The only cap-twelve windows of 28 gaps starting at odd primes ≤127 begin at 3 and 127, with normalized apex 1 and 0, respectively. So at these bounded actual starts the height-four cutoff is already depth 27. This is a finite exclusion, not a restriction on arbitrarily large starts.

[Exact standalone JavaScript replay](https://github.com/eliottcassidy2000/math/blob/07b3a8efd286448364f0c23b35d5e3e758645a97/04-computation/gilbreath_cap_twelve_height_four_exact_replay_20261214.js) verifies the DAG bounds, the parity/word census, all six omission certificates, the small-prime cases and the bounded CRT search. The computation preserves the prime-start residue together with the extreme row; retaining only the extreme bit without its address does not give the cutoff.
