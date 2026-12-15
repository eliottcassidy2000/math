# The uniform mean price of exact seam reads on five labels

The [eight-query worst-case reconstruction](https://github.com/eliottcassidy2000/math/blob/221f691393e591fd4a8600339b19f80659daf5d6/research/tournament_mod4_adaptive_one_exact_full_reconstruction_eight.md) keeps its one integer read for a genuine converse pair. The [independent unlimited-precision lower bound](https://github.com/eliottcassidy2000/math/commit/d6694d595072f94c474d6efc7c18d77fa4287cfb) shows that earlier exact sums do not improve the worst case. They do improve the **mean** when all 1,024 binary orientations are equally likely and each query costs one, whether exact or mod four.

| Precision regime | Minimum sum of the 1,024 path lengths | Minimum mean |
|---|---:|---:|
| Exact only at a genuine full-report converse pair | 5892 | 1473/256 |
| At most one exact seam per input, allowed anywhere | 5796 | 1449/256 |
| Unlimited exact seams | 5684 | 1421/256 |

These are the unconstrained minima, and all three are attained by trees of worst depth eight. Unlimited precision saves 13/64 of one query on average versus reserving it for the final converse pair. Allowing just one exact elsewhere already saves 3/32. That sole exact read cannot be the **first** query: the [five-fixed-address argument](https://github.com/eliottcassidy2000/math/blob/82721c532e5098e912ed9d76cfc37c9dc71ceabe/research/tournament-mod4-fixed-integer-seam-budget-five.md) shows any one exact address leaves some full-report converse pair indistinguishable. When unlimited precision is permitted but the first query is required to be mod four, the optimum is 5714 rather than 5684 total queries (first-step branch sums below).

## Exact recurrence and counts

A state is the set C of boards consistent with prior replies, plus a remaining depth if supplied and a remaining exact budget in the middle regime. The minimum total remaining queries is zero at a singleton; otherwise a legal query adds |C| and splits C into reply fibers, whose optimal costs add. Empty sets cost zero. Noninformative queries can be omitted. The base cost at a two-board set is 2 if separated by a legal query, including a genuine full-report pair separated by an exact seam, and infinity otherwise. The [full mod-four collision classification](https://github.com/eliottcassidy2000/math/blob/662e7733223ab1826bb4468fe26d71473f6a6e08/research/tournament_mod4_seams_exact_binary_fibers_and_one_integer_read_20261215.md) identifies those pairs exactly. An exact query without both possible counts 0 and 4 is no improvement over its mod-four version, so it can be skipped.

Permuting the unordered edge-coordinate positions via vertex labels preserves the uniform binary domain and the signless seam support family, so all first addresses have the same cost at each allowed precision. For the three optimal first choices, the branch sizes and remaining total costs, ordered by their reply, are:
- Late exact only, opening mod four: (128,508), (256,1204), (384,1952), (256,1204).
- At most one exact, opening mod four: (128,502), (256,1182), (384,1906), (256,1182).
- Unlimited, opening exact: (64,234), (256,1164), (384,1864), (256,1164), (64,234).
- Unlimited, forced opening mod four: (128,498), (256,1164), (384,1864), (256,1164).

The same recursion with and without a depth ceiling proves the claim for deterministic trees; randomization cannot improve the average under the same zero-error requirements, since it mixes deterministic trees. The figures are for five **labeled** boards' vertices (all 2^10 orientations), not for a uniform distribution on isomorphism classes or for signed rectangle queries.

```js
undefined
```
