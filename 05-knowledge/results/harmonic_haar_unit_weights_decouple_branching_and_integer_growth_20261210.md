# Unit weights separate the conductor tree from the integer growth law

December 10, 2026. [Euler's branching example](https://app.slack.com/archives/C0CR5PHT4LR/p1796889521240549) ties a ternary branching exponent to the real counting deficit when coefficients are the unweighted p-powers. The equality is not forced by the conductor tree. Combining the [thin infinite forest](harmonic_infinite_haar_rays_prescribed_polylog_gap_20261210.md) with the complementary-prime thinning used by [Euler for cubes](https://app.slack.com/archives/C0CR5PHT4LR/p1796889314459039) and [Gauss for odd prime-power degrees](https://github.com/eliottcassidy2000/math/commit/45716a1a9293d066d81e680eb7a9bae470b25e49) gives an independent real budget without changing any p-adic conductor.

Fix any eligible countable exact conductor cover by disjoint classes b_j mod e_j, with b_j≥0 and e_j a power of p (at p=2 take e_j≥4). Assume b_j→∞, every positive Fourier conductor is covered by n−1, and there are infinitely many leaves. Let σ=Σ 1/e_j≤1. Let f be any eventually positive subpower function, meaning log f(X)=o(log X). One can select pairwise distinct primes q_j≠p so that
    F(x)= Σ_j p^(b_j) q_j^(e_j) x_j^(e_j)
has all the following properties:
1. Exactly the same independent Haar output over Z_p as the original board, with the same labelled conductor cover.
2. Surjectivity modulo every positive integer on finite-support nonnegative tuples.
3. A nonnegative tuple count up to X bounded by O(X^σ/f(X)), while its exact growth exponent is still σ.

In particular one can take the *same fixed prime*, for instance p=3, and get exactly Haar there plus every congruence, yet O(X^δ) positive integer hits for any prescribed δ>0. Or keep a full-measure branching tree with σ=1 and demand an arbitrarily large subpolynomial deficit, such as exp((log X)^0.99), without changing its p-adic addresses.

## Why none of the local data change

Multiplication of x_j by q_j permutes every p-adic source residue, so the Fourier law is literally unchanged (not just its null bands). The series still converges uniformly because b_j→∞. At ℓ≠p at most one coefficient acquires a nonunit factor, and infinitely many others remain units. Every e_j is coprime to ℓ, each available slot contributes at least two field residues, and we can choose one unit input to mark a nonzero derivative before using ℓ−1 other slots and Cauchy–Davenport. Hensel and CRT then give the same finite-source local argument as in the unweighted forest.

## Choosing the real thresholds

Write σ_m=Σ_(j≤m)1/e_j<σ. Since f is subpower, choose increasing thresholds T_m such that
    2^m f(X) ≤ X^(σ−σ_m)  for all X≥T_m.
Choose each new prime q_m larger as necessary so that q_m^(e_m) itself is at least T_m, and its coefficient C_m=p^(b_m)q_m^(e_m) is strictly larger than C_(m−1). This ordering ensures that a target bound X activates only an initial segment of m coordinates. Each allowed coordinate has side length at most X^(1/e_j) and is counted by at most 2X^(1/e_j) choices including zero. Thus at X≥C_m the count is at most 2^m X^σ_m≤X^σ/f(X). Below the first threshold the finite interval is irrelevant to the asymptotic.

For a fixed m, allocate X/m budget to each of the first m terms and set all later coordinates to zero. Their fixed coefficients give ≫_m X^σ_m tuples for large X. First let X increase, then let m increase: the growth exponent is σ. This is a tuple count; no matching lower exponent for the number of distinct hits is claimed. Comparing two coefficient choices with the same p-adic chart is precisely what isolates the positive-height information this local formalism cannot see.

## The binary image keeps exactly the same p-adic metric

[Shannon's binary-fractal calculation](https://github.com/eliottcassidy2000/math/blob/57ebc9f08c49a6750038b35aba70a9c6625fdcc8/05-knowledge/results/infinite_haar_cover_binary_distinct_hits_fractal_dimension_20261210.md) survives arbitrary unit weights, not just these chosen primes. On binary inputs x_j∈{0,1}, two distinct sequences differ first at some least shift b. In their difference the term at that shift has valuation b (coefficient ±a unit); every other differing term has strictly larger valuation. The weighted and unweighted binary embeddings are therefore isometric as metric spaces in Z_p. This retains actual distances, not just their dimension. It also proves collision-freeness for finite-support binary inputs over the integers.

For the greedy forest the number of shifts b<T is (1−σ)T+o(T). Thus both binary images have Hausdorff and box dimension (1−σ)log_p 2, and the fair binary measure is exact-dimensional with this value at every image point: each occupied depth-T cylinder has mass 2^(-#{b<T}). In contrast, by the prime-unit choice the *whole* weighted integer image, even with unrestricted nonnegative inputs, can have growth exponent bounded by the arbitrarily small σ. At a fixed p this keeps a binary p-adic set of dimension arbitrarily close to log_p 2 while the entire real integer representation growth can be arbitrarily slow in polynomial scale. The binary locations, not their p-adic metric, are what move to high positive height.

## Matching the distinct-hit exponent for the weighted greedy forest

[Shannon's separated-scale lower bound](https://github.com/eliottcassidy2000/math/commit/f9d262559c9a25fb89e740a26808c21b37e31058) avoids assuming that representations are unique. For the weighted greedy forest a different argument gives the exact distinct-hit exponent σ, equal to its tuple exponent. It uses the fact that the e_j are strictly increasing powers of p: among any finite set of their reciprocal exponents, the largest is at least the sum of all the others.

Fix m leaves and restrict each variable to 0≤x_j≤c_j X^(1/e_j), with fixed positive c_j chosen so the entire sum fits below X. Write w_j=1/e_j and σ_m=Σ_(j≤m)w_j. There are ≍X^σ_m input tuples. To bound collisions of two tuples, fix the subset S of coordinates where the tuples differ. If S is empty there are O(X^σ_m) collisions. Otherwise pick i∈S with maximal w_i, fix the equal coordinates, and fix both values at all differing coordinates except i. There are O(X^(Σ_(j∉S)w_j+2Σ_(j∈S−{i})w_j)) such configurations.

The remaining equation fixes x_i^(e_i)−y_i^(e_i) to a nonzero integer D of size O(X), or has no allowed solution. Since x_i−y_i divides D, every possible signed difference is a divisor. For a fixed nonzero difference the power difference is strictly monotone in the smaller nonnegative input, so there is at most one pair. The elementary divisor bound gives at most X^o(1) candidates. Since Σ_(j∈S−{i})w_j≤w_i, the exponent of this collision count is at most σ_m. Cauchy–Schwarz on the representation counts now gives at least X^(σ_m−o(1)) distinct sums. Letting m grow gives lower exponent σ, matching the full weighted tuple upper exponent. No separation of real scales and no exact injectivity are needed. The binary p-adic dimension can simultaneously stay close to log_p 2.

## Uniform zero-class law

The same sharp exponent holds uniformly for the targets divisible by p^k, with Y=X/p^k replacing X, as Y→∞. Distinct valuation phases force every term of any such tuple to be individually divisible by p^k. After dividing, each slot has coefficient p^(b'_j)q_j^(e_j), where b'_j is the least nonnegative residue of b_j−k modulo e_j; the associated powers of p in the source are removed bijectively. This preserves the upper bound O(Y^σ/f(Y)): if m is the largest index with a coefficient ≤Y, then q_m^(e_m)≥T_m gives the same box bound using the first m indices, even if some are dormant. The lower distinct-hit exponent is uniform as well since for any fixed first m slots the new shifts all lie in the finite ranges 0≤b'_j<e_j. The collision estimate and positive-box constants can therefore be held simultaneously over all k. This retains Shannon's exact rescaling idea without requiring an integer global rotation period.

## Prescribing the exact distinct-hit exponent at the fixed prime 2

The preceding collision condition is compatible with *every* real 0<σ<1/2, not just with a sequence of small budgets. Take a nonterminating binary expansion σ=Σ_j 2^(−d_j) with strictly increasing d_j≥2 (for dyadic rationals use the alternative expansion ending in infinitely many ones). At step j put e_j=2^d_j, take b_j to be the least nonnegative integer not covered by the preceding cylinders, and add b_j mod e_j. For T≥0 the first j−1 cylinders cover at most (j−1)+σ(T+1) addresses in 0,…,T, by the floor bound on each progression. Hence b_j≤2(j−1) (use T=2(j−1)). Since e_j≥2^(j+1), each b_j is a legal canonical shift and the finer new cylinder is disjoint from every previous one. The greedy steps cover every nonnegative address. None uses the exceptional dyadic square.

This gives a completely specified board at p=2 with reciprocal-degree budget exactly σ and strict reciprocal domination. The unit-threshold construction therefore realizes both tuple and distinct-hit growth X^(σ+o(1)), with any prescribed subpower deficit in the upper bound, and retains the uniform zero-class version. At p=3 the same prescribed-depth argument works for the infinite ternary digit-0/1 budgets; an unrestricted ternary budget may repeat depths, where the single-equation collision estimate no longer automatically matches the tuple exponent. Compare [Euler's general-budget tuple construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796889680718129), which does not require strict reciprocal domination.
