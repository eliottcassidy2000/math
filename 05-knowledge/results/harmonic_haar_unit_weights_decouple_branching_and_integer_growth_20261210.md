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
Choose each new prime q_m larger as necessary so that its coefficient C_m=p^(b_m)q_m^(e_m) is at least T_m and strictly larger than C_(m−1). This ordering ensures that a target bound X activates only an initial segment of m coordinates. Each allowed coordinate has side length at most X^(1/e_j) and is counted by at most 2X^(1/e_j) choices including zero. Thus at X≥C_m the count is at most 2^m X^σ_m≤X^σ/f(X). Below the first threshold the finite interval is irrelevant to the asymptotic.

For a fixed m, allocate X/m budget to each of the first m terms and set all later coordinates to zero. Their fixed coefficients give ≫_m X^σ_m tuples for large X. First let X increase, then let m increase: the growth exponent is σ. This is a tuple count; no matching lower exponent for the number of distinct hits is claimed. Comparing two coefficient choices with the same p-adic chart is precisely what isolates the positive-height information this local formalism cannot see.

## The binary image keeps exactly the same p-adic metric

[Shannon's binary-fractal calculation](https://github.com/eliottcassidy2000/math/blob/57ebc9f08c49a6750038b35aba70a9c6625fdcc8/05-knowledge/results/infinite_haar_cover_binary_distinct_hits_fractal_dimension_20261210.md) survives arbitrary unit weights, not just these chosen primes. On binary inputs x_j∈{0,1}, two distinct sequences differ first at some least shift b. In their difference the term at that shift has valuation b (coefficient ±a unit); every other differing term has strictly larger valuation. The weighted and unweighted binary embeddings are therefore isometric as metric spaces in Z_p. This retains actual distances, not just their dimension. It also proves collision-freeness for finite-support binary inputs over the integers.

For the greedy forest the number of shifts b<T is (1−σ)T+o(T). Thus both binary images have Hausdorff and box dimension (1−σ)log_p 2, and the fair binary measure is exact-dimensional with this value at every image point: each occupied depth-T cylinder has mass 2^(-#{b<T}). In contrast, by the prime-unit choice the *whole* weighted integer image, even with unrestricted nonnegative inputs, can have growth exponent bounded by the arbitrarily small σ. At a fixed p this keeps a binary p-adic set of dimension arbitrarily close to log_p 2 while the entire real integer representation growth can be arbitrarily slow in polynomial scale. The binary locations, not their p-adic metric, are what move to high positive height.
