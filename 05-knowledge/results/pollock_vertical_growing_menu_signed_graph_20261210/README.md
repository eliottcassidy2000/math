# Vertical Pollock menus of logarithmically growing size

This extends the seminar's [fixed three-target and run law](https://github.com/eliottcassidy2000/math/tree/792b9cde6404085b8e76e62d890b19efdbad61e1/05-knowledge/results/pollock_vertical_pair_independence_three_point_resonance_20261210) by combining its edge-sign graph with the horizontal discussion's character-trace estimate. The gain is a sign criterion and a uniform error for **arbitrary** vertical menus, including menus whose sizes grow. This does not give integer polygonal representations.

Let p>7, with a in F_p satisfying 243a²=1. For t in F_p put A=1−243t², D=1−27t²; let U and V denote the number of F_p roots minus one of X³−X−6t and Y³−12Y+972t²−20. Off A D=0 put B(t)=2U+χ(A)V. Take distinct shifts h in a set H of size k, and count t at which B(t−h) follows any specified word on {6,−3}, with b of its k entries equal to −3. Discard all t where a shifted A or D vanishes.

**Theorem.** Make an edge graph Γ on the finite branch points, with short edge (h−a,h+a), long edge (h−3a,h+3a) for each h. Put r=|V(Γ)|−#components and ε=χ(−3). Label each short edge by χ(−243) and each long edge by χ(−243)ε. If some cycle has label product −1 the count is exactly zero. Otherwise the count is

    p · 2^(−r) · 9^(−k) · 4^b + O((k+1)(16/9)^b sqrt(p)),

with an absolute implied constant, independent of H and the word. A sufficient asymptotic range is (k+1)2^r 9^k(4/9)^b=o(sqrt(p)).

**Proof.** The two discriminant square classes are A and −3AD. Write s_h for χ(A(t−h)) and l_h for χ(D(t−h)); the two cubic signs are s_h and ε s_h l_h. A finite branch support is an incidence vector over F_2. Its relations are the cycle space and the rank is r. Each short or long factor is a constant times its two linear roots; both leading constants have the same square class (ratio 9). A cycle of length m picks up the factor χ(−243)^m; this vanishes from the criterion on a bipartite graph but matters for wrapped circuits. Thus the general criterion is:
    
    for every graph cycle C, χ(−243)^|C| · ε^(#long(C)) = 1.

This is precisely the existence of vertex signs realizing the edge labels, proven by propagating an arbitrarily chosen sign from a root in each component. The factors are exact, not statistical.

Each individual shifted cubic is geometrically S3 (the first cubic has no polynomial root by degree and the second similarly, since a polynomial root would have degree 2/3, and both discriminants are geometrically nonsquare). A rational root of a monic polynomial is integral over the polynomial ring, hence polynomial in t. In the total geometric subgroup of S3^(2k), the vectors in the commutator lie in F3^(2k) and project onto every coordinate A3. The sign action on the coordinates has pairwise distinct characters: the first cubic supports have size two, the second size four, and no set of size <p can be unchanged by a nonzero translation. Averaging the character projectors over the sign 2-group isolates all coordinates, showing that the total geometric subgroup contains the full A3^(2k). The arithmetic Frobenius coset projects to one affine sign coset of size 2^r; on each sign pattern its A3 letters vary freely.

On an unramified t, the extreme B=6 forces both Frobenius elements to be identities; B=−3 forces both to be 3-cycles. This uses that the root-minus-one values are 2,0,−1 and that U=2,−1 both have first sign +1. Both extremes therefore prescribe s_h=+1, l_h=ε. The criterion above asserts exactly that this sign pattern belongs to the coset. When compatible the coset average is 2^(−r) times (1/9) or (4/9) per target.

To control the error, on S3 expand the identity and 3-cycle indicators in the characters (trivial, sign, standard): coefficients respectively (1,1,2)/6 and (1,1,−1)/3. Their sums of absolute coefficients times representation dimension are 1 and 4/3. Tensor the expansions and restrict each term to the actual arithmetic group; no independence is assumed for this estimate. For a term of dimension d, use its finite-monodromy sheaf on the open projective line. All ramification is tame since p>7 and the containing group order has only 2 and 3 as prime factors. There are at most 4k+1 deleted geometric points, including infinity. The compactly supported trace formula and the tame Euler characteristic bound give an error at most (4k+1)d sqrt(p) after extracting the contribution of the geometric invariants. That contribution is p times the trace averaged over the arithmetic coset (the group average projects onto invariants). Weight 0 follows from finite monodromy, and the H_c^1 eigenvalues have absolute value at most sqrt(p). Summing the character weights gives (16/9)^b. See [Deligne, La conjecture de Weil II](https://numdam.org/articles/10.1007/BF02684780/) for the weight bound.

**Corollaries.** For h=0,2a,…,2a(k−1), k≥2 and k+3<p, Γ has k+3 vertices, is connected (the short chain and the boundary long edges), and is bipartite. Thus r=k+2. For ε=+1, the all-6 run is guaranteed for k≤(1/(2 log 18)−δ) log p, and all-−3 for k≤(1/(2 log 8)−δ) log p, for each fixed δ>0 and sufficiently large eligible p. Any prescribed mixed word uses the intermediate base 18(4/9)^(b/k). If ε=−1 and k≥3, the four-edge cycle made of three adjacent short edges and one long edge forbids every all-extreme word. For a forest (any H), r=2k, with no obstruction even in the negative twist. The same two uniform log constants are then 1/(2 log 36) and 1/(2 log 16). Joint signs, not separate cubic densities, are what changes the guaranteed window.

**Finite controls.** With normalized shift indices [0,1,2] and [0,1,3], use h=2a times index. Their rank is respectively 5 and 6 for the primes below. Counts (all 6, all −3), after discarding singular inputs:

    p       [0,1,2]     [0,1,3]
    1009    (0,2)       (0,0)
    1019    (0,0)       (0,0)
    10007   (0,0)       (0,15)
    10009   (2,18)      (0,12)
    65521   (6,200)     (1,104)

At 65521, predicted all-−3 main terms are approximately 179.76 and 89.88. These are controls, not evidence for any uniform bound stronger than the theorem.
