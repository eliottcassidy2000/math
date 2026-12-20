# Nonadaptive quartic palette queries gain a factor t², not iterated logarithms

For fixed t≥1, the least common generator cap of t **preassigned** two-relator exact-probability queries distinguishing all quartic palette types is
```
G_nonadaptive(p,t) ~ (6/(π² t²)) p (log p)².
```
Thus the [adaptive iterated-log saving](https://github.com/eliottcassidy2000/math/blob/cdf8632ec5bab81f2dd58969c369507b9bdc102c/research/cauchy-quartic-palette-full-probability-adaptive-budget.md) is genuinely a feedback gain. For any fixed t≥2 the ratio of the nonadaptive to adaptive caps is asymptotic to (log p / log^(t) p)²/(4t²). Both models observe exact probabilities; neither is a sample-complexity theorem.

## Lower bound: a codeword is a colored partition

Let R=(p−1)/2 be the number of ordinary types. By the exact Pfaffian capacity and distinct partition responses, these R types must receive distinct ordered t-tuples of ordinary partitions. The total of all their coordinate weights is bounded by t times the per-query budget in blocks of eight generators.

If M_t(W) is the number of t-tuples of total weight at most W and A=π√(2/3), the [Hardy–Ramanujan asymptotic](https://ramanujan.sirinudi.org/Volumes/published/ram36.html) gives
```
log M_t(W) = A√(t W) + O_t(log W).
```
For the upper bound, sum over at most (W+1)^t weight vectors and use Σ√(wᵢ)≤√(tW). For the lower bound, allow each coordinate independently all partitions of weight at most floor(W/t), and use the cumulative asymptotic. Consequently the R-th cheapest tuple has weight asymptotic to (log R)²/(A²t), and the sum of the R cheapest weights is asymptotic to R times this same number. The latter follows by bounding between the weights at ranks εR and R and then letting ε decrease to zero. Averaging over t query coordinates yields the lower bound.

## Matching construction: rotate the coordinate names

Assign the harmonic type the all-empty code and exclude that tuple from the ordinary choices. Order the remaining tuples by total weight. Inside each weight tier, order by complete orbits under cyclic permutation of the t coordinates. Take the first R tuples in this order. Every completed orbit contributes exactly the same total weight to every coordinate, even if its size is a proper divisor of t. At most one orbit is used partially, adding at most O_t((log R)²) to the maximum coordinate budget above the average. The all-empty exclusion costs only a cutoff-level tuple. Each per-query partition assignment is realized by direct sums of alternating companion blocks; for fixed t each assigned partition has only O_t((log R)²) parts and is far below the number of available quartics in its type. Multiplying the balanced coordinate budget by eight gives the claimed constant.

The argument needs symmetry of the *ordered* codebook under rotation, not of all its partition outcomes after labels are forgotten. It is a finite palette result and makes no claim about consecutive primes.
