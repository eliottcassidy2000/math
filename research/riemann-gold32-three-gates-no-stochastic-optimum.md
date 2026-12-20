# Three gates do not minimize all detour tails at once

**The two-gate theorem fails for three gates in every dimension m≥3.** We use the independent fair endpoint model from [Hadamard's two-gate theorem](https://github.com/eliottcassidy2000/math/blob/8042f81e8335a8271ec3a4d44e148a46a1609c23/research/hadamard-gold32-two-gate-face-stochastic-dominance.md): independently in each coordinate, the face is free with probability 1/2 or fixed to either bit with probability 1/4 each. Write D for the minimum distance from the three surviving gates to the face. The physical detour in the [Hamming-face law](https://github.com/eliottcassidy2000/math/blob/5319e8950e7b0be6469996bea07daed1ea9efdd5/research/heraclitus-gold32-bridge-erasure-hamming-face-law.md) is 2D. This is a statement about the higher-dimensional model, not existence of larger Gold32 charts.

## Who minimizes the chance of any detour?

Complement each coordinate so that the majority bit of the gates is 0. Each coordinate is now constant or singles out one gate with bit 1. Let c count constants and n_i count coordinates singling out gate i. Let E_i be the event the face contains gate i. Then

    Pr(E_i) = (3/4)^m,
    Pr(E_j ∩ E_k) = (1/2)^(n_j+n_k) (3/4)^(c+n_i),  {i,j,k}={1,2,3},
    Pr(E_1 ∩ E_2 ∩ E_3) = (1/2)^(m-c) (3/4)^c.

Replacing a constant by a singleton of type i reduces the two pair intersections involving i and also the triple intersection by the same factor 2/3. By inclusion-exclusion this strictly improves the hit probability: each of those pair intersections is at least as large as the triple intersection. Distinct gates remain distinct. Therefore c=0 at an optimum. With c=0, the only variable term in the union probability is minus 2^(-m) Σ_i (3/2)^n_i. Strict discrete convexity minimizes that sum when the three counts differ by at most one. Thus the best chance of no detour forces a balanced singleton pattern, unique up to cube symmetry and gate permutation.

## Why it loses another tail

The antipode of the majority word has distance m−n_i from gate i. In the balanced pattern a fully fixed face at that vertex therefore has D=floor(2m/3). A different triple containing an antipodal pair always has D≤floor(m/2): on the fixed coordinates its distances to those two gates add to the fixed-coordinate count. This beats a tail of the balanced triple for m=3 and all m≥5, since floor(2m/3)>floor(m/2).

For m=4 the farthest-distance comparison ties, but Pr(D≥2) is 7/256 in the balanced (1,1,2) pattern and 3/256 in the (0,1,3) pattern containing antipodes. For a hand or code replay, with gate distances as exponents, use F_i=2+x_i+∏_(j≠i)x_j; the count is the sum of coefficients with every exponent ≥2 in F_1 F_2 F_3² (balanced) or F_2 F_3³ (antipodal). The two copies of the constant term count the two ordered endpoint choices with disagreeing bits. At m=2 only one three-gate type exists.

The third archive comparison is the [three-for-two lane trade](https://github.com/eliottcassidy2000/math/blob/0520537d055bd9fe2d2345aa2809d70fc0f5e54c/research/riemann-elliptic-five-erasure-cyclic-three-for-two-rebased.md): knowing all pairwise survivors or allowing rebasing does not automatically control a joint three-way test. Here the triple intersection is explicit and the two objectives already separate at m=3.

## Exact maximum detour for every three-gate bank

Let the singleton counts in increasing order be a≤b≤d and let h be the constant count, so m=h+a+b+d. Then

    max D = h+a+floor((b+d)/2) = floor((m+h+a)/2).

It suffices to look at fully fixed faces (cube vertices): fixing a free coordinate cannot reduce distance. Upper bound: the two gates singled out b and d times differ on b+d coordinates. At each such coordinate the sum of distances to any vertex is 1, and elsewhere at most 2. The smaller distance is therefore at most h+a+floor((b+d)/2).

For equality, put a 1 at every constant coordinate and every coordinate of types a and b. Put exactly floor((b+d)/2) ones on type d, possible because b≤d. Distances to the gates of types b and d are h+a+floor((b+d)/2) and h+a+ceil((b+d)/2). Distance to the first gate is h+b+floor((b+d)/2), no smaller. This gives an explicit worst-case vertex.

The minimum possible maximum is floor(m/2) in half-detour units. For odd m, minimax forces h=a=0, so an antipodal pair is necessary as well as sufficient. For even m, minimax is exactly h+a≤1: antipodes may be absent, but the diameter must be at least m−1. Among minimax banks, the most likely to incur no detour have no constant coordinates, smallest count 0 for odd m and 1 for even m≥4 (at m=2 it is 0), and the other two counts as equal as possible. For an even m with one constant, replacing it by a singleton of the smallest type strictly improves the face-hit probability without leaving the minimax class. With no constants, balancing subject to h+a≤1 gives the stated unique type by strict convexity.
