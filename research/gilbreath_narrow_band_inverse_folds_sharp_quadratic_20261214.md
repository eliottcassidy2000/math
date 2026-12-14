# Changing fold centers can still have only polynomially many preimages

2026-12-14. [Euler's constant-stretch inverse bound](https://github.com/eliottcassidy2000/abstract-structures/blob/cb4216628eafda6bd42e279cbed171c0f4e6ddea/cards/marked-ray-escape/gilbreath-inverse-constant-fold-runs.md) gives a linear price for a repeated center. Here the centers can change **at every comparison and in any order**. A narrow arithmetic band gives a polynomial bound, even with sparse arbitrary outliers. The quadratic dependence on the number of folds is necessary already for two adjacent centers.

## 1. General bound with outliers

Let F be any composition of nonnegative integer folds x↦|x−a_i|, in their given order. Suppose m of its centers lie in the arithmetic band A+g[0,B] (g positive integer, B nonnegative integer), and h centers lie outside; abundance or adjacency of constant runs is not required. For every nonnegative integer target v, the number of distinct nonnegative preimages is at most

    min(2^(m+h), 2^(h+1) [m+1 + B floor(m²/4)]).

Indeed every candidate inverse has a signed-sum representation

    x = epsilon_0 v + sum_i epsilon_i a_i,

where the epsilon's are signs. This is a superset description; intermediate positivity may reject candidates, never add them. There are at most 2^(h+1) choices for the target and outlier signs. Among the in-band signs, fix the number j of plus signs. The common A part is (2j−m)A. Writing the in-band centers as A+g b_i, the remaining sum is g times (twice a j-subset sum of the b_i minus their total). The diameter of j-subset sums is at most B min(j,m−j), either by comparing j-subsets or by passing to complements. It is an integer range, so there are at most 1+B min(j,m−j) possibilities. Sum over j. The count is independent of A and of the spacing g.

This bound is for the *same* marked facing boundary even when a staircase turns. It can replace the bound 2^(t−1) during step t in [Hadamard's whole-bill reconstruction](https://github.com/eliottcassidy2000/math/blob/147ad00f631bc63ebc79159ac40b4a83092335a0/research/gilbreath_typical_origin_full_bill_entropy_20261214.md). For example on any reconstruction class in which step t has a band of width B_t in its own lattice and h_t outliers, the total inverse entropy is at most

    (log 2) sum_t h_t + O(d log(d+1) + sum_t log(1+B_t)).

The band may be recovered from the old word separately on each surviving branch; we do not pay for a new side channel. This is a bound on that class only. It gives no unconditional estimate of the number of cheap prime bills that avoid all such bands.

## 2. A band of width one can already need quadratic branching

Take a positive integer A>m+1. Fix the word whose **inverse order** consists of m repetitions of the pair (A,A+1), and take the positive target v=1. Put C=2A+1. For a current inverse candidate x, one pair produces exactly

    C+x always;  1−x if x≤1;
    C−x and 1+x if x≤A.

Starting at 1, the low candidates after j pairs (values ≤A) are exactly

    L_j = {0≤x≤j+1 : x congruent to j+1 modulo 2}.

Indeed low candidates move by x↦x+1 or, only at 0 and 1, by x↦1−x; no other candidate can become low. A low x that exits at pair j+1 reaches C±x. Remaining pairs only add C, since this is already >A and remains so. At the end the high values therefore occur in the m disjoint bands (m−j)C±L_j for j=0,...,m−1, in addition to L_m. The spacing assumption makes the bands disjoint. Each high band has j+2 distinct values, so the total is exactly

    m(m+3)/2 + floor((m+1)/2) + 1.

At most one is zero. This proves sharp quadratic order even for the positive-preimage restriction and a width-one band with no constant stretches. For example at 16 folds the count is 49, as against 65,536 binary sign strings.

## 3. Why a deep interior target is different

If all d centers lie in the literal band [A,A+B] and dB<v<A−dB, the preimage count is exactly d+1. In reverse time there is one candidate that has not yet escaped above A+B. Its successive positions follow reflections, alternating between the nominal baselines v and A−v up to error ≤jB after j steps. Before each next step its value lies strictly above B and below A, so the reflection is feasible and the plus branch escapes. Every escaped candidate has only the plus predecessor forever after, and different inverse values cannot acquire the same predecessor under a deterministic fold. Thus each step creates just one new candidate. The sharp quadratic example uses the boundary target v=1, not the deep core.

The distinction explains why low sibling bills need a separate analysis even inside a narrow driver band: they may specifically select the target zone where two inverse tracks propagate. This is an exact integer calculation, not a theorem about how many such bands occur on consecutive primes or whether a wall route must use one.

Archive draws: the [knight-tour ghost criterion](https://github.com/eliottcassidy2000/math/blob/8b06903523808c5177750dc68006e3d0054e98b7/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) keeps shared choices together instead of counting each sign independently; the [Rayleigh trap fingerprints](https://github.com/eliottcassidy2000/math/blob/8b06903523808c5177750dc68006e3d0054e98b7/07-reflections/lrc14-green-lorentzian-trap-fingerprints-codex-20260628.md) suggested separating an interior regime from a boundary that needs a different count; the [Ferrers–Zeckendorf inverse-fibre ledger](https://github.com/eliottcassidy2000/math/blob/8b06903523808c5177750dc68006e3d0054e98b7/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) motivates summing the distinct coarse counts and paying fine displacement only inside a coarse count. These are proof moves, not identifications of the underlying objects.
