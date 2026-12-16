# Complete randomized batch hierarchy for one core and one erasure

One physical core flag distinguishes a zero baseline from each of m≥2 rivals. Rival i also differs on its own private petal of q_i≥1 flags and nowhere else. One physical erasure is fixed before the reader's private coins. Queries are once-only, every query in a batch is charged, and error probability must be zero. Set q=min_i q_i and Q=Σ_i q_i.

| Petals | One batch | Two batches | Three batches | Four or more |
|---|---:|---:|---:|---:|
| m=2 | 3 | 2+1/(2q+1) | 2+1/(2Q+1) | 2+1/(2Q+1) |
| m=3 | 4 | 3+1/(3q+1) | **3+1/(3Q+1)** | 3 |
| m≥4 | m+1 | m+1/(mq+1) | m | m |

One batch is the fixed covering bound. The two-batch row was [priced separately](https://github.com/eliottcassidy2000/math/blob/f7f99dc518617f9a7b2fe7c1325e97e780003cac/research/fermat-sunflower-one-erasure-exact-randomized-two-batch-core.md); the unrestricted expected values are [known](https://github.com/eliottcassidy2000/math/blob/723e02d80238975cec912227dbdc129989a231fe/research/sunflower-one-shared-flag-one-erasure-randomized-cliff.md). Here the new issue is precisely when three batches suffice.

## Clean-path accounting

Against a core erasure with a baseline input, every reader needs a live zero from each petal. A deterministic reader charging exactly m on that input cannot query the core at all. Its all-live baseline path is therefore identical: exactly one query per petal, in nonempty batches of sizes b_1,...,b_j summing to m. Every queried flag might be the single erased flag, so the reader needs a remaining batch after the last of these j private batches. With r batches in total, j≤r−1.

Now erase a uniform flag among all Q private flags, still on the baseline. Of the Q possible erased flags, exactly m hit a clean-path query. An erasure on the kth clean batch forces at least S_k+1 queries, with S_k=b_1+...+b_k, because the erased query leaves its rival possible until at least one further query. Other erased flags yield the clean cost m. The expected lower bound is
```
m + (sum_k b_k^2 − m^2 + 2m)/(2Q),
```
using sum b_k S_k = (m²+sum b_k²)/2. If r=3 and m=2 or 3, the best clean-batch partitions (1,1) and (1,2) both leave a numerator of two, hence a private-distribution lower bound m+1/Q.

For arbitrary private randomness, compare two classes of deterministic trees. Trees costing m against core erasure have the lower-bound pair (m, m+1/Q). Trees costing at least m+1 there have the pair (m+1,1). Any mixture therefore has worst expected cost at least m+1/(mQ+1), by balancing the columns. This applies to m=2 or 3 with three batches.

## Matching policies

On a private hit, spend the next batch on the live core and stop; otherwise query one random flag in each petal in the stated batches, stopping at any 1. The baseline is the highest cost for each fixed erasure. Mix the following private-first strategy with the core-first strategy at probability 1/(mQ+1) for core-first:

- **m=2:** use two singleton batches. Make petal i the late one with probability q_i/Q. Hit there costs one extra; an early hit charges exactly two. Thus every fixed private erasure gives the same expected surcharge 1/Q.
- **m=3:** put petal i alone in the first batch with probability (1−q_i/Q)/2. If hit early the cost is two, if hit in the later pair the cost is four. Each fixed private erasure again gives expected surcharge 1/Q. The probabilities sum to one and are nonnegative.

For **m≥4**, use two nearly balanced private batches with a uniformly randomized ordered partition into sizes floor(m/2),ceil(m/2). Keep the third batch for recovery. Conditional on finding a given fixed erasure, a petal's average cost is exactly 1+(m²+sum b_k²)/(2m), which is at most m for these sizes precisely when m≥4. No hit and core-erasure inputs cost m, giving the matching lower bound. For m=3, four batches allow three singleton batches in a uniformly random order plus recovery, giving conditional average cost exactly three. This proves the entire table without enumerating query trees.

Thus, three petals are exceptional: they need *four* batches to attain unrestricted expectation, although every m≥4 needs only *three*. The obstruction is the last safe private opening, not the arithmetic or label alphabet.
