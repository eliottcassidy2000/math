# The best of the four input flop sweeps has sharp approximation factor 7/6

2026-12-11. [Hadamard's Kemeny reduction](hadamard_kemeny_flop_complexity_and_distortion_20261211.md) gives a 5/4 upper bound on the simple approximation that tries the four input ballots as packed sweep orders. For block endpoints, its exact worst-case limit is **7/6**, and the following finite bound is attained for every b≡1 mod 8 with b≥9:

    best input sweep / exact distance ≤ 1 + (b−1)/(2(3b−1)).

Unlike a bound on Kemeny score by itself, this uses the b² cross-row swaps that cannot be improved by any route. The theorem concerns this particular approximation algorithm, not hardness of achieving a better approximation.

## Upper bound from the split counts

Let n_j count the pairs with minority size j∈{0,1,2} in the four rankings. The local Kemeny contribution is at least n_1+2n_2. The mean Kemeny cost of the four input rankings is exactly (3/2)n_1+2n_2: unanimous pairs contribute zero, 3–1 pairs contribute one on three ballots and three on one, and tied pairs contribute two everywhere. Therefore Euler's exact packed-ranking formula gives

    best sweep / optimal
      ≤ 1 + n_1/[2(b²+n_1+2n_2)]
      ≤ 1 + binom(b,2)/[2(b²+binom(b,2))].

Monotonicity in n_1 and n_2 proves the displayed finite factor.

## A sharp family using a comb of reversals

Use a common reference order 1,2,...,b. Assign each vertex i<b one of four colors. Construct ballot j recursively processing i=b−1,...,1: put i at the right end of the already ordered suffix if its color is j, otherwise put it at the left end. For a pair i<k the relative order is reversed from identity exactly in the ballot whose color is assigned to i. Hence every pair is 3–1, the strict majority is the identity, and ballot j disagrees with it in exactly the total of the weights b−i assigned that color.

When b−1 is divisible by 8, partition the consecutive weights 1,...,b−1 into packets of eight. In each packet pair the smallest with largest, second smallest with second largest, and so on. The four pairs have equal sum; give one to each color. Consequently each ballot has exactly binom(b,2)/4 minority pairs, making all four input sweeps cost b²+(3/2)binom(b,2). The optimal sweep is the reference order with cost b²+binom(b,2), attaining the bound exactly. Thus even an acyclic majority profile can be worst-case for the four-ballot heuristic; the loss is not due to a difficult majority cycle.

At b=9 an explicit color assignment for vertices 1 through 8 is 0,1,2,3,3,2,1,0. The exact distance is 117; every one of the four input sweeps costs 135.
