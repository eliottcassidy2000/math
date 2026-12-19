# The full tag versus extra-read tradeoff on actual prime cones

In the width≥5 cap-14 model (at most two ordinary gaps above 8), trust top parity and the complete direction log. Let D=2t+e+1 be the fault distance and Q≥D the maximum number of fresh second-bit locations selected before their answers. The tag is any fixed function of S=Σ floor(half-gap/2). For the first-positive-hot-depth label, the exact minimum alphabet on **actual consecutive-prime windows** is
```
D       tag size when Q=D             when extra reads change it
1       2                             1 at Q≥2
2       2                             1 at Q≥3
3       2                             1 at Q≥5
4       2                             1 at Q≥6
5       2                             1 at Q≥8
6       2                             unchanged
7–8     3                             unchanged
9–12    4                             unchanged
≥13     5                             unchanged
```
With no fresh reads it is five, by the [actual prime span clique](./gilbreath-five-span-symbols-actual-prime-clique.md). The Q=D baseline and the lower bounds for D≥7 come from [Euler's matching prime certificates](./gilbreath-noisy-span-tradeoff-actual-prime-certificates.md). The new part is how much **extra** reading eliminates the tag, and where no amount of extra second-bit reading can save a tag symbol.

## Two- and three-word families price themselves

The [all-width wheel bank](./gilbreath-span-collisions-are-unit-endpoint-transfers.md), restricted to width≥5, has 555 two-word collision fibers and nine three-word fibers. Among the triples, one has three distinct labels, five have two labels and three have one. No fiber has four candidates. In every two-word fiber with two labels the full second-bit distance is at least five. In each three-word fiber with two labels there are **five** cells at which the singleton-label word differs from *both* other words, sufficient at Q=D for D≤5.

The only three-label fiber consists of windows starting at 18041, 6323 and 426383. There are respectively (6,3,3) sites isolating each of the three words from the other two. Thus the minimum Q is max(ceil(3D/2),2D−3) for D≤6. For the lower bound let x_i count the selected isolating sites of word i. Then each pair requires x_i+x_j≥D, giving the first term on summing; a word with capacity three forces the second term. For attainability, for D≤5 use either the balanced triple floor(D/2),ceil(D/2),ceil(D/2) within the capacities, or when D is even use (D/2,D/2,D/2). These give 2,3,5,6,8. No tag is needed at those read counts because every other wheel fiber is cheaper. Conversely this named triple of actual windows proves necessity when dropping the tag.

For D=6 even the *entire* second-bit cones of the two actual windows at 13903 and 15073 have distance only five with different first-hot labels. That proves that one tag is impossible at any Q. For D≥7 the cliques in Euler's certificate consist of actual pairs whose whole-cone distances are already below D. Their lower bounds are therefore independent of Q. Upper bounds throughout are the earlier coloring tags plus at most D reads. All assertions about the optimum are nonadaptive.

## Finite replay addition

Group the unrestricted pairs from the published cap-14 audit by the full trusted key, ignoring span, at width≥5. For a triple, a useful binary cell is uniquely labeled by its minority word. Count its three capacities by taking the full second-bit cones as in the linked certificates. This should yield the following signatures (capacity of a singleton *label* reported for two-label triples):
```
word count  distinct labels   fibers   signature
2           1                345     irrelevant
2           2                210     smallest distance 5
3           1                  3     irrelevant
3           2                  5     singleton-label capacity 5 in every fiber
3           3                  1     (6,3,3)
```
Actual primality and interlopers for the three-label fiber and the D=6 pair are verified in Euler's prime certificate. For example the D=6 pair's words are (2,3,4,5,1) and (2,3,4,5,3).

## Archive connections

- [One-contact noisy search](./gilbreath_one_contact_sharp_noisy_search_20261214.md) distinguishes the base fault-read requirement from extra locating work. Here the single three-label fiber independently determines all five read surcharges.
- [Unoriented-cycle tournament fibers](./ramanujan_tournament_unsigned_c3_fiber_tree_and_noisy_read_budget_20261214.md) likewise determines a noisy repair budget from the actual sizes and structure of fibers, not the aggregate number of collisions.
- [Mixed cusp replay](../04-computation/planar_jc48_sep08_mixed_cusp_braid.py) is an independent exact test that retains several named local cases. Here the three isolating capacities are the actual finite register; replacing them by average distance would miss the 8-read rung.

These are cap-limited translated cones, not a solution for the wall at prime 2.
