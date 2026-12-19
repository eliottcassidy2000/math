# One corrected span trit handles two lies and one erasure

Use the [cap-14 translated-cone model](./gilbreath-cap14-span-mod3-fiber-noisy-recovery.md): width at least four, ordinary gaps at most 14 and at most two above 8, with trusted parity and every adjacent comparison sign. The [mod-7 audit](./gilbreath-smallest-span-modulus-endpoint-only.md) preserves exact-span collisions and handles two lies plus one erasure, but needs seven span symbols. A **three-symbol** span tag suffices for that mixed budget, even for full word recovery.

For a word of half-gaps w let S=Σ floor(w_i/2). This is equivalent to the actual span once its trusted parity row is given: physical span =4S+2Σ(w_i mod 2). Use the fixed tag
```
c(S) = 1 if S=2, and (5−S) mod 3 otherwise.
```
Thus the ordinary trit needs just one exception. After this tag and the trusted transcript, every residual fiber has at most two words, and any two differ in at least six second-bit cells. Choose six separating cells after the trusted information, simultaneously, with no need to adapt to the fresh answers. Their distance permits two lies plus one known erasure. The tag itself is trusted in this model.

## Exact conflict graph

From the [all-width pair census](./gilbreath-span-collisions-are-unit-endpoint-transfers.md), keep widths≥4 and put an edge between the compressed spans of any colliding pair whose full second-bit cone distance is <6. The 18 unordered edges for full word recovery are
```
(2,6) (2,8) (3,4) (3,5) (3,7) (3,8)
(4,5) (4,8) (4,9) (5,6) (5,7) (5,9)
(5,10) (6,7) (6,8) (7,8) (7,9) (8,9).
```
There are no loops. The displayed c colors these edges properly. In addition, regrouping the surviving pairs by the complete transcript and tag gives no repeated key, so all residual fibers really are pairs. This second check is needed: minimum distance alone does not allow six reads to cover different pair supports in a larger fiber. The unrestricted frontier is already empty at width 16, so there is no untested large-width range.

## Three symbols are necessary even on actual consecutive primes

Already at width four the three spans S=3,4,5 form a triangle of actual first-hot disagreements, each edge at distance below six. The following are the actual prime windows, listed with both endpoints:
```
S=3,4:  61 67 71 73 79               | 271 277 281 283 293
S=3,5:  1597 1601 1607 1609 1613    | 10313 10321 10331 10333 10337
S=4,5:  1993 1997 1999 2003 2011    | 457 461 463 467 479
```
Each row shares all trusted parities and signs. The second-bit distances are 4,5,4 respectively. Assigning the same tag to the ends of any edge makes the first-hot label unrecoverable even with the entire second-bit cone: one erased differing answer and two lies on each side can make the reports agree. Hence any fixed tag depending only on S needs at least three symbols, even for first-hot recovery alone. The claim does not lower-bound tags that also depend on the full sign transcript. Finally the actual equal-span pair at starts 2767 and 22721 remains after **every** span-only tag, proving that six targeted fresh bits are necessary for the mixed budget as well.

## Replay filter

Generate the unrestricted necessary-wheel pairs using the published all-width recursion. For [n,u,v,hu,hv] with n≥4, form S(u),S(v) and seed d_i=((u_i−v_i)/2) mod 2. Its Pascal triangle is obtained by repeating d=d.slice(1).map((x,i)=>x^d[i]); sum every row to get the second-bit distance. Collect the edge whenever that sum is below 6. When the tags match, assert distance≥6 and that the key (trusted parity/sign transcript, tag) occurs for only one pair. For the three actual triangle edges, deterministic trial division of every odd position between the displayed endpoints certifies the listed primes and the composite interlopers.

## Archive connections

- [Hadwiger–Nelson on marked tournament cards](../05-knowledge/results/hadwiger_nelson_mod19_tournament_20261208.md) separates a marked comparison from the same unmarked geometry. Here the conflict graph is likewise a graph of pairs that fail a specified test, not a graph of numerically close spans alone.
- [Overlapping Ferrers profiles](./erdos25-overlapping-product-ferrers-sharp-haar-transfer.md) warns against treating all local observations as independent. Regrouping after coloring is essential here to distinguish genuine two-word fibers from unrelated pairwise distances.
- [Collatz inverse-fibre braid](../05-knowledge/results/arithmetic_braids_20260917_collatz.md) motivates keeping the one exceptional marked address rather than abandoning a good periodic register. Here only S=2 needs recoloring.

This is a bounded-gap translated-cone theorem and does not prove Gilbreath's conjecture.
