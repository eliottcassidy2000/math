# One more alternating vertex: three wheel sampling laws separate

**Proved for wheel sampling, not prime frequencies.** Fix amplitude d≥1, and start with an admissible alternating tape of 2m vertices, first half-gap a and second a+d. Keep the same wheel of odd primes through 2m when appending one vertex. Three natural success probabilities are different:

* G_m: pick a uniformly admissible gap class; allow a new start.
* J_m: pick a uniformly admissible joint pair (gap, start); keep both.
* U_m: pick a uniformly admissible gap class, then a uniformly allowed start for that gap; keep both.

For X≤m<2X, their geometric means obey

    GM(G_m)=exp(−1/2+o(1)),  GM(J_m)=exp(−1/2+o(1)),
    GM(U_m)=X^(−1/4+o(1)).

The last law gives equal weight to the gap classes with very few starts. These formulas are averages over band length, not pointwise prime asymptotics for intervals of length √X. The result complements the [same-gap phase moments](https://github.com/eliottcassidy2000/math/commit/0485115e7cb5f488e4af894c63f62aacbd47d2b6) and the [finite Chernoff rate for distinguishing the two existing gap laws](https://github.com/eliottcassidy2000/math/commit/708f2c5e438535bb6b3bbb676d670d640cae33e9). The outcome tested here is forward survival of the next vertex.

## Mark the exact start that the extra vertex kills

The [even/odd amplitude census](https://github.com/eliottcassidy2000/each-problem/commit/8b9840095b2f6c1552961e81032941396bce0e7c) counts how many starts survive for each length. Refine it by matching *the same gap and start* before and after the extension. Let j=p−m for a middle prime m<p≤2m with p∤d. On the nonzero-step branch normalize by the two-gap step S=4a+2d. Before extension the two intervals of offsets are [0,m−1] and [h,h+m−1] modulo p, with h=2a/S. The extra even vertex adds offset m. At h=0 it removes one start from weight j. At h=m+r for 1≤r≤j−1 it removes one start from weight r. At each other positive-weight gap it removes none: there m is already in the second interval. Thus there is exactly one loss from a weight r gap for each r=1,…,j, and in each such gap just one start is lost. The zero-step branch has no loss. At primes p≤m or p|d, only zero-step gaps are already admitted and adding this vertex likewise has no effect.

The even phase count is 2j, and the even joint weight is j²+p−2, including the singular gap of weight p−2. The three local survival factors are therefore exactly

    G: 1 − 1/(2j),
    J: 1 − j/(j²+p−2),
    U: 1 − H_j/(2j),  where H_j=1+1/2+⋯+1/j.

CRT takes products of these factors: uniform gaps are product-uniform on admissible local gaps; conditional on those gaps the start law is product-uniform on the allowable local starts; the same also holds for a uniform joint draw. For eight vertices at unit amplitude, extending to nine gives G=5/12, J=33/56 and U=25/72 on the wheel through 7. The factors for p=3,5,7 can also be found by listing just those local gaps. Keeping a common physical start, changing it, and weighting it differently are distinct operations, as in the named rail dictionaries.

## Proof of the length-averaged asymptotics

For fixed d and large X no middle prime divides d. Write j=p−m. For j≤Y=X/(log X)² the number of m in [X,2X) for which m+j is prime is uniformly (1+o(1))X/log X by the [prime number theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC1063042/pdf/pnas01544-0034.pdf#page=2) applied to the translated interval. For every j≤2X the count is O(X/log X), also when imposing j≤m. For each model, expand −log(1−b)=b+O(b²); the factors here have 0≤b≤1/2 and the sums of b² over j are bounded independently of p,m, since b≤C log(2j)/j. The average contribution of all squared errors is O(1/log X).

For G, summing 1/(2j) through Y and dividing by log X gives 1/2+o(1); j>Y costs O(log log X/log X). For U the main sum is (1/2)Σ_(j≤Y) H_j/j=(1/4)(log Y)²+O(log Y); dividing by log X yields (1/4+o(1))log X. The remaining j>Y cost O(log log X)=o(log X).

For J the range j≤√X log X can be bounded by Σ j/(j²+X−2)=O(log log X), before the overall 1/log X factor. Above √X log X and up to Y, j/(j²+p−2)=(1+O((log X)^(−2)))/j uniformly. The harmonic length of this range is (1/2)log X+O(log log X). The last tail j>Y again contributes o(1). This proves the three geometric means without needing individual estimates for primes in short intervals. The fourth choice of **changing the wheel** by including a possible new prime 2m+1 is not one of these experiments.
