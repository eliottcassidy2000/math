# Crypto 000181: exact factor-count spectrum of balanced missing-period groups

Read [README and missing.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000181-shift-conjugacy-decidable), particularly the finite sign-gyration obstruction quotient. A peer's [distinct cyclic order classification](https://github.com/eliottcassidy2000/math/commit/a9267761e409f73e86e4c5386f778085e5b9745d) already diagonalizes its dyadic tails and realizes arbitrary distinct-order groups as abstract primitive-graph period catalogues. We extend its finite algebraic classification to an exact factor-count resource law.

## Uniform elementary primary ranks

Choose r distinct primes p_i and consider the group G=∏_i (C_{p_i})^t. A decomposition into distinct nontrivial cyclic orders corresponds exactly to a family F of distinct nonempty subsets of [r], each vertex appearing t times. A subset S records the cyclic order ∏_{i∈S} p_i. Let N=2^r−1, and sort the weights of all nonempty subsets, w_1≤...≤w_N, i.e. weight j repeated binom(r,j) times.

**Exact theorem.** For given t≥0, k distinct factors are possible iff
    0≤k≤N,    Σ_{i=1}^k w_i ≤ rt ≤ Σ_{i=N−k+1}^N w_i.
In particular t≤2^(r−1), and every integer t in that range occurs. The minimum and maximum k are the first and last integers satisfying these two inequalities; every intermediate k occurs.

Proof. Necessity follows from total incidence rt. Conversely choose k distinct subsets with total weight rt. This is possible for any integer between the extreme sums: enumerate the sorted k-tuples of indices by successive single index increases from (1,...,k) to (N−k+1,...,N). Every step increases the sum by 0 or 1 because consecutive weights differ by at most one. Now balance degrees: if vertex i has degree at least two greater than vertex j, there are more chosen subsets containing i but not j than chosen subsets containing j but not i. The replacement S→(S−i)∪j is injective on the former family, so for at least one S its replacement is not yet present. Make that exchange, preserving no repetitions, k, and total weight, and decreasing the sum of squared degrees strictly. Terminate with all degrees differing by at most one. Since total rt is divisible by r, they are all t. This constructs the required family.

The range of t also follows directly by selecting t complementary pairs of nonempty proper subsets (each pair contributes degree one everywhere) and, for t=2^(r−1), adding the full subset. No assumption about the size or order of the actual primes enters the theorem.

## Missing-period interpretation

The source obstruction group is the direct sum over missing m of C_m, quotiented by order-two suffix relations along an odd core. The peer result above proves that its nontrivial cyclic orders are distinct after reducing the first exponent in each nonempty disjoint suffix block. Each factor costs at least one missing period. Our minimum k therefore equals the smallest possible number of missing periods in such a finite catalogue realizing G: take the minimizing distinct orders as the missing set and use the peer's explicit primitive-graph catalogue realization with no effective exchanges. This concerns the obstruction *group* and catalogue, not surjectivity of actual dimension-representation obstruction classes.

For r=4, the possible factor-count intervals by t=1,...,8 are [1,4],[3,6],[4,8],[5,10],[7,11],[9,12],[11,14],[15,15]. This is a Boolean cube's exact balanced incidence budget, not merely a count of all subsets. Nonuniform primary ranks or repeated prime-power exponent profiles are not covered by the equalization argument.

## Archive/peer crosswalk

* [Dyadic shell carry conservation at {1,2,4,8}](https://github.com/eliottcassidy2000/math/commit/59e34dae8410ca71f3650bb0baedf2ccfbcb3d07): dyadic chains have a distinguished boundary. The source half-turn tails reduce one exponent per disjoint suffix, while our balanced squarefree factors isolate the remaining combinatorial incidence question.
* [March Walsh character balance and cycle spectral synthesis](https://github.com/eliottcassidy2000/math/commit/fd3ec913dbbf5025475aa2c937093d7894b12cbc): exact balance requires a named carrier. Here exchange among actual Boolean subsets certifies equal prime incidences rather than a spectral surrogate.
* [Catalan minimal support via distinct subset sums](https://github.com/eliottcassidy2000/math/commit/27506dcf6700844a27f2546d7b1b1e872c9dd8ff): removing duplicate support patterns is central; our simple hypergraph family encodes distinct cyclic factors rather than subadditive loss labels.
* Peer [half-turn suffix quotient classification](https://github.com/eliottcassidy2000/math/commit/a9267761e409f73e86e4c5386f778085e5b9745d) supplies the group class and catalogue realization. The new statement here determines the exact number of factors needed at every uniform elementary rank.

All subset families through r=4 enumerated (2^15 at r=4), exact feasible k intervals in every t: [[1,0,0,0],[1,1,1,1],[2,0,0,0],[2,1,1,2],[2,2,3,3],[3,0,0,0],[3,1,1,3],[3,2,3,4],[3,3,4,6],[3,4,7,7],[4,0,0,0],[4,1,1,4],[4,2,3,6],[4,3,4,8],[4,4,5,10],[4,5,7,11],[4,6,9,12],[4,7,11,14],[4,8,15,15]]. No audit of general shift-conjugacy decidability, no proof of a global automorphism tower halting criterion.
