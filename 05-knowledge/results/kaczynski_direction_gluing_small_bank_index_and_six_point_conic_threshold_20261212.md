# Six directions already break matroid gluing for every prime p≥7

The [sharp seven-direction threshold over F₅³](./kaczynski_direction_gluing_minimal_matroid_failure_f5_rank3_20261212.md) is genuinely characteristic-specific. Over F_p³ for every prime p≥7, **six is the first failure**. Six points in general linear position can lie on a conic or not, with identical matroid U_(3,6); their integral gluing distinguishes the two. An exact index formula for small banks gives *both* Smith digits without a point-board Smith enumeration.

## Integral index theorem for at most p directions

Let D be k distinct dual projective directions in F_p^d, d≥2, with 1≤k≤p. Use the [integral direction gluing quotient](./hadamard_integral_direction_gluing_detects_dimension_20261212.md). Put r=k(p−1), M=⊕ A_(p−1) for the k integral zero-sum marginal vectors, and L=A_(p^d−1) for zero-sum functions on the board. Let A:M→L pull back and add the marginals, and B:L→M be its adjoint, the level-set sums. Thus BA=p^(d−1)Id and the projection numerator is AB. Write r_A for the rank of A modulo p. Then

    v_p |G| = (d−3)r + k−1 + 2r_A.

Here r_A is explicit: for j=0,...,p−2 take the matrix V_j whose columns are the values of all degree-j homogeneous monomials on the k direction coefficient vectors. Then

    r_A = sum_(j=0)^(p−2) rank V_j.

To see this, the zero-sum functions of one F_p coordinate are exactly polynomials of degree at most p−2: the sum of the top monomial x^(p−1) is −1 and every lower monomial sums to zero. Pullbacks of the homogeneous-degree pieces stay independent across degrees, since all coordinate exponents are less than p.

### Why there is only one saturation digit

Put U=A(M)⊗Q, K=U∩L and K'=U∩L*, where L* is the dual of the zero-sum lattice. Thus functions in L* have sum zero and pairwise differences integral. Compute at p; all indices here are p-powers by BA=p^(d−1)Id and L*/L of order p^d.

If A(f) belongs to K', isolate f_i as follows. For each other direction j pick a translation lying in ker ℓ_j but not ker ℓ_i. Apply all k−1 corresponding difference operators. It annihilates every other summand and applies to f_i a product of k−1 nonzero translation differences on the cyclic p-site marginal. If k≥2 the initial common fractional part has gone, so the result is an integral marginal. On the p-adic augmentation lattice a nonzero translation difference is a unit times ζ_p−1: the cyclic augmentation ideal is the rank-one cyclotomic lattice, and (ζ_p−1)^(p−1) is p times a unit. Since k−1≤p−1, every f_i is therefore in p^(−1)M_i. The k=1 case follows directly because differences between marginal values are integral and the values sum to zero.

In particular K/A(M) is killed by p, with exponent of its order r−r_A by reducing A modulo p. Also [K':K]=p: at most p because each pulled-back f_i has denominator at most p, and at least p by using one constant fractional part 1/p marginal with sum zero. Finally B(L)^*=A^(−1)(K'), while [M*:M]=p^k. Thus

    [M:B(L)] = [K':K] [K:A(M)] / p^k.

Compute the index of P_D(L) over K, inserting the common superlattice p^(−d+1) A(M), to get

    |G| = p^((d−1)r) / ([K:A(M)] [M:B(L)]).

Substitution gives the displayed theorem. It is the integrality of a **single lifted bank** that the individual marginals alone did not express.

## Six on a conic versus six off it

In dimension three the exponent bound on G is p², so its order and the rank of AB modulo p determine both Smith multiplicities. As in the [quadratic-block calculation](./hadamard_direction_gluing_distinguishes_equal_matroids_20261212.md), the prime-digit numerator splits by degrees j in its input variable, with blocks of ranks

    rank(V_(p−1−j) V_j^T),  j=1,...,p−1.

The constant input block is deleted by the zero-sum restriction. This follows immediately by expanding each indicator 1−ℓ(x−y)^(p−1); binomial coefficients are units and multinomial factors only rescale monomial rows or columns.

Take six projective points with no three collinear. Quadratic evaluation has rank t=5 if all six lie on a conic, and t=6 otherwise. Indeed every five of the points impose independent conditions on quadratics: at each target pair off the other four points and take the two lines through the pairs. No line meets the target by the arc hypothesis. Thus the conic through the first five is unique; its sixth evaluation decides the extra rank. Cubic evaluation is full (cover the other five points by three lines missing the chosen target), and then every larger degree is full as well, by multiplying a target indicator by a power of a linear form nonzero there. Consequently

    r_A = 1+3+t+6(p−4),
    rank(AB mod p) = 6p−29+2t.

The formulas above now give:

| six-point arc | number of p² factors | number of p factors |
|---|---:|---:|
| on a conic | 6p−19 | 13 |
| not on that conic | 6p−17 | 11 |

Both configurations exist for every p≥7. For p≥11 choose five points on a nonsingular conic. The conic and their ten secants cover at most (p+1)+10(p−1)=11p−9 points, strictly fewer than p²+p+1. A point outside gives the required sixth point off the conic; a sixth conic point gives the other bank. For p=7, use the five points (1,t,t²), t=0,...,4; add (1,1,0) off the conic or (1,5,4) on it. Direct determinants of the ten possible secants verify the off-conic choice. At p=7 the Smith pairs are (23,13) and (25,11).

## Why five cannot fail in dimension three

Rank at most two is controlled by the [planar plus ambient shift theorem](./hadamard_integral_direction_gluing_detects_dimension_20261212.md). For a spanning set of at most five in the plane, quadratic evaluation is full unless four are collinear, when its rank is four (three from the line and one additional point). The interpolation proof is the same line-pairing argument: if no four are collinear, at a distinguished point the other at most four points lie in classes of size at most two on its radial lines, so pair distinct classes and choose lines missing the target. With four collinear, their line restrictions have rank three and a quadratic vanishing on that line separates the fifth. Cubic and higher evaluation are always full in the spanning case: among at most four other points, at least two can be paired on a line avoiding the target unless all five are collinear. Thus all ranks entering r_A and the first-digit blocks depend only on the matroid. Since p≥7, degrees 1 or 2 always pair with a full degree at least 3, which removes any possibility of a hidden middle pairing. This proves minimality at six.

The result makes the extra data concrete: in characteristic at least seven, it is already incidence with a quadratic curve, not an additional linear dependence. It does not supply a global integral lift for an absolute shtuka.

Archive lenses: [the equal-matroid F₅ example](./hadamard_direction_gluing_distinguishes_equal_matroids_20261212.md) isolates a quadratic pairing; [the ramified Pisano lattice](./absolute_pisano_ramified_phase_20261209/README.md) motivates finding the real saturation depth and not only its reduction; [the mixed Smith-power hierarchy](./kaczynski_cycle_clock_smith_power_marginal_hierarchy_20261212.md) distinguishes a simultaneous probe from separate one-prime marginals.
