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
