# A two-step spacing law and an exact runner decimation for the septenary fiber

Use [Kaczynski's four complete-residue homometric motifs](https://github.com/eliottcassidy2000/math/blob/8d375796c890a4c58558f77afaf4eb3b6ed9d160/05-knowledge/results/kaczynski_ferrers_quaternary_septenary_homometric_fibers_20261211.md). They give Ω(n^(log_7 4)) different strong Ferrers starts at one two-clone response. Two further consequences are exact: the normalized height limit has a two-step pair-spacing law, and the full runner collision blocks at a denominator divisible by 7^j forget the first j motifs.

## Which scale separates two height addresses?

Write S={0,1,5,10,11,13,16}, T={0,1,3,6,11,12,16}, S*=16−S, T*=16−T. For a motif M let F_M(t)=sum_{x in M} t^(16−x). The centered and scaled heights are within O(2^(-l)) of their finite products, by the [exact affine-height identity](https://github.com/eliottcassidy2000/math/blob/9c8cfea57c193d30b570327cd8a8e0a734af8b2c/05-knowledge/results/hadamard_ferrers_exact_autocorrelation_fiber_spacing_20261211.md). The infinite height address is

    Y(m) = product_{i>=0} F_(m_i)(2^(-7^i)).

These products converge uniformly. The first unequal reflected exponent of any two motifs is either 1 or 3. Among six unordered motif pairs, the four cross pairs between {S,T} and {S*,T*} differ at exponent 1; the remaining two pairs differ at exponent 3. At a first disagreement j, with t=2^(-7^j), all subsequent factors contribute 1+O(t^7), uniformly. The motif difference is ±t^d+O(t^(d+1)), where d is 1 or 3. The exact gap law as j grows is therefore

    |Y(m)−Y(m')| = P_j 2^(-d 7^j)(1+O(2^(-7^j))),
    P_j = product of their common factors at positions i<j.

The common factor product is bounded above, and uniformly above 1 for j>=1 (already the first motif contributes a positive term at exponent at most 4). For any shallow index not covered by the asymptotic, disjoint cylinders are still separated: the reflected exponent supports are distinct by stripping the first residue class reps, and infinite support is guaranteed by all the single nonconstant high-scale factors. Each binary expansion has infinitely many 1s, so two different supports cannot be a dyadic double expansion. Compactness then yields a positive gap for the finitely many shallow cylinders.

The cylinder argument from the [ternary fiber](https://github.com/eliottcassidy2000/math/blob/61c8599abeb04eef22e5e33190cbac990a962246/05-knowledge/results/riemann_ferrers_two_clone_logarithmic_fractal_and_lrc_collision_split_20261211.md) now gives the critical Hausdorff gauge (log(1/r))^(-log_7 4), with positive finite measure. The pair law is more informative. Let Y,Y' be independent fair infinite addresses. For each fixed 1<=theta<7 and all sufficiently large k,

    4^k Pr(|Y−Y'| <= 2^(-theta 7^k)) =
        1/2    for 1<=theta<3,
        1/4    for 3<=theta<7.

To see this, agreement through index k always qualifies and has probability 4^(-k-1). At a first difference exactly at k, the exponent-3 pairs qualify precisely when theta<3, adding another 4^(-k-1); the exponent-1 pairs never qualify in this range. A first difference before k is too large, including the nearest earlier index with exponent 3<7. At theta=1 or 3 the matching exponent is excluded because P_k is uniformly above 1, not included by the weak inequality. Thus the logarithmic power is sharp but does not describe the oscillating pair constant. This is a spacing law for a constructed fiber, not a claim that every pair from an arbitrary response has one of these scales.

## Full runner collision partitions: exactly strip the low motifs

For a finite word of k motifs define the speed support A by sums x_0+7x_1+...+7^(k−1)x_(k−1), x_i in the i-th motif. For any j between 0 and k and any positive integer m, let B be the upper-tail speed support, with positions j through k−1 rescaled by 7^j. The full occupied collision-block size multiset at the reduced denominator q=7^j m is exactly 7^j copies of the multiset for B at denominator m.

Indeed, the low-block support L is a complete transversal modulo 7^j by successive reduction mod 7. Each speed splits uniquely as a+7^j b with a in L and b in B. Two such speeds collide modulo 7^j m only if they have the same a, and then iff the b's agree modulo m. Equivalently, the subpartition indexed by a has just the tail collision sizes; the quotient shift from a is immaterial. This includes m sharing factors with 7. At m=1 the blocks are all uniform. For fixed m the lower j choices are completely invisible to this entire partition, not just the pair histogram.

For example, change only the last motif from S to T and take q=5·7^(k−1). Every low-block residue has pattern (1,3,3) versus (1,1,1,4), both with six pairs but with two versus four triples. So an exact third-order separation can be placed at arbitrarily deep denominators in the same family. At q=6·7^(k−1) the local patterns are (1,2,2,2) versus (1,1,1,1,3): three pairs each, zero versus one triple. The pair counts match at *all* denominators because the full difference ledger is shared. This strong residue restriction should not be conflated with the assertion that all collision partitions agree.

Exact checks: all 64 length-three words, all four stripping depths, and m=2,...,14 (3,328 comparisons); all six first-difference exponents computed directly from the motifs. The asymptotic spacing and the decimation identities above are proofs, independent of the finite checks.
