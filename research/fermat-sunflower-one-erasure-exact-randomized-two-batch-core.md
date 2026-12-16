# One erased report: exact two-batch randomized price by physical core size

There are m≥2 rivals. Relative to the zero baseline, rival i is one on all s shared flags and all q_i≥1 flags in its disjoint private petal, and zero elsewhere. One report may be erased, at a physical flag fixed before private randomness. Queries in a batch are all charged and never reread. Write q=min q_i.

| Shared stock s | Exact zero-error worst-input expected cost in two batches | Exact fixed size |
|---:|---:|---:|
| 0, q≥2 | m+1/q | 2m |
| 0, q=1 | impossible | impossible |
| 1 | **m+1/(mq+1)** | m+1 |
| ≥2 | 1+1/s | 2 |

For m=1 all s+q_1 distinguishing flags are interchangeable; if this number is at least two the two-batch value is 1+1/(s+q_1), and the fixed value is two. The central result is the unique-core row. It complements the [unrestricted expected one-core theorem](https://github.com/eliottcassidy2000/math/blob/723e02d80238975cec912227dbdc129989a231fe/research/sunflower-one-shared-flag-one-erasure-randomized-cliff.md) and [equal-petal two-batch law without a core](https://github.com/eliottcassidy2000/math/blob/a93feccd59c3c198bee74b0e40e1ae19c4442aee/research/fermat-erasure-sunflower-randomized-two-batch-minimax.md).

## Unique shared flag

There are two policies. A queries the core alone, and if it is erased queries one flag per petal in the second batch. B queries one uniformly random flag per petal in parallel, and if any query is erased without a 1, uses the guaranteed-live core. On baseline inputs the two columns of the cost table are core erased and worst private flag erased:
```
A:   m+1       1
B:   m         m+1/q
```
No-erasure and nonbaseline cases can only improve these bounds. Mix A with probability 1/(mq+1) and B otherwise, equalizing the columns.

For a lower bound test deterministic openings against two distributions on baseline inputs: erase the core, or erase a uniform flag in a smallest petal. If the opening contains the core, its first column is at least m+1. If it opens no core and omits a petal, then on an erased core that still-unresolved petal needs insurance in the only remaining batch: the continuation must tolerate an erasure on any one of its queried flags. Indeed, the first transcript was all-live, so neither core erasure nor any possible private erasure has been revealed. Thus with k≥1 unqueried petals the second batch needs either one core plus at least one private flag in each of the k petals, or at least two private flags in each. Adding the opening yields at least m+1. If it opens every petal without the core but doubles any petal, it has already paid m+1 as well. In all these cases its second column is at least one, so it is dominated for this lower-bound game by A's column bounds. The only remaining shape is B: exactly one private flag per petal, no core. Its first column is at least m; the selected flag of a smallest petal is erased with probability 1/q, forcing one more query there or at the core. This yields B's two lower bounds. Balancing the lower-bound table proves optimality.

This strictly separates two batches from full adaptive randomness whenever m≥2. For m≥3 the latter costs exactly m; for m=2 it costs 2+1/(2(q_1+q_2)+1). At m=3,q_i=1, the exact two-batch cost is 13/4, versus unrestricted 3 and deterministic worst case 4.

## Other core sizes

With no core, a uniform erasure in the smallest petal forces at least 1+1/q expected reads there, plus once in every other petal. To attain this in two batches, query one uniform flag per petal in the first and repair a possible erasure in the second. If q=1, one rival can be completely erased. With s≥2, query a uniformly chosen core flag first, and another only if that is erased. For the lower bound erase a uniform core flag against the baseline. A policy starting with exactly one core flag pays one plus an extra read with probability 1/s. Any other nonempty opening charges at least two if it has two or more queries, or needs a further read if it starts with just one private flag, because m≥2; postponing all queries to the last batch cannot help. Fixed feasibility requires two distinguishers in every rival support, proving the fixed column. For m=1 the symmetric argument uses the whole distinguishing stock.

## Scope

A shared flag is one physical report, not a parity computed from separate queries. These are exact expected costs against an oblivious erasure, not a lower bound on actual consecutive prime gaps or on literal Collatz multiplication-table products.
