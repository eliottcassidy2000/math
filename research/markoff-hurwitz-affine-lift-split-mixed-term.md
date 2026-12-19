# Seven affine residue roots split six-to-one at the next digit

Extend the [integral unit comparison](https://github.com/eliottcassidy2000/math/blob/eba83a5508c9e58e7ecf95dc678816e62e168d11/research/markoff-hurwitz-star-equivalence-integral-lift-thickness.md) to the full affine space, for a family in the triangular form of [Abdón et al., arXiv:2612.27711v1](https://arxiv.org/html/2612.27711v1). Let E=3^m with m≥1, let a≡1 mod 3, and let 3^(m+1)|b (b may be nonzero). Define
```
F = x^E + x^(2E)y^E + x^(2E)y^(2E)z^E + a − bxyz.
```
For k≥1, put h=min(k,m+1). The number of affine zeros of F modulo 3^k is exactly
```
N_k = 3^(3(k−1)−max(0,k−m−1))
      · (6 · 1_(a≡1 mod 3^h) + 1_(a≡−2 mod 3^h)).
```
Thus at the first level there are seven roots, not the nine of the ordinary affine diagonal x+y+z+a. The matched unit tori do have the same residue count, and Euler's [weighted first-zero prefix decomposition](https://github.com/eliottcassidy2000/math/blob/553ec735d872d8d06c7339087536220bd51d9f95/research/triangular-markoff-exact-local-torus-diagonalization.md) puts the affine counts on the right footing.

## Mark and count the residue balls

If x is zero modulo 3 there are no roots. If x is a unit but y is zero modulo 3, the sign of x must be −, and z may be any residue: three balls. If x and y are units but z is zero modulo 3, both signs must be +: one ball. If all three are units, there are three balls, with exactly one plus for the transformed unit variables below. The finite-field count is 3+1+3. In the three first-prefix balls and three full-unit balls the sum of the powers modulo 3^(m+1) is −1. In the middle ball it is +2. Those are the six and one in the formula.

## Why the count persists at all depths with the mixed term

Work over Z_3 with normalized Haar measure and condition on the valuations of all three original variables; the coordinate hyperplanes of literal zeros have measure zero. In the conditioned stratum change the **unit parts** by
```
(ξ_x, ξ_y, ξ_z) ↦ (ξ_X, ξ_Y, ξ_Z) = (ξ_x, ξ_x² ξ_y, ξ_x² ξ_y² ξ_z).
```
This is a triangular unit automorphism, preserving Haar measure and transporting fixed residue signs bijectively. The monomial valuations in the transformed pure variables are E times v_x, 2v_x+v_y, and 2v_x+2v_y+v_z, respectively. On a residue root v_x=0, the first pure term is the E-th power of a unit, and any nonunit pure term is zero modulo 3^(m+1), since E≥m+1. Each unit pure term reads its fixed sign up to that same level.

Now fix the transformed unit parts ξ_Y,ξ_Z and vary t in ξ_X=ε(1+3t), where ε is its prescribed sign. The map t ↦ (ξ_X^E−ε)/3^(m+1) is an onto isometry of Z_3: the difference valuation is v_3(t−t') by the odd-prime principal-unit powering law, and this gives a bijection at every finite level. The term bxyz, after this change at fixed valuations and fixed other units, is a fixed multiple of ξ_X to an integer power. This follows from the integral inverse triangular unit matrix and includes negative powers of a unit. After division by 3^(m+1), it is strictly contracting as a function of t: unit powers on the fixed sign class gain at least one further factor 3 when t changes. Adding a strict contraction to the onto isometry leaves an onto isometry (reduction is injective, hence bijective, at each finite precision). Therefore in each of the seven residue balls the value of F is uniformly spread over its prescribed additive 3^(m+1)-coset. Averaging over the conditioned valuations leaves this law unchanged. Multiplying the probability by 3^(3k) proves the formula.

At m=1 and b=0 or 9, direct affine counts at k=1,2,3 are (7,162,1458) for a=1, (7,0,0) for a=4, and (7,27,243) for a=−2. Thus one can keep six balls or just one with the same mod-3 input, or kill all seven, and the three choices survive a genuine nonzero mixed term divisible by the stated modulus. This only concerns the indicated coefficient range; a mixed term with unit coefficient is a different lifting problem.

The [wild principal-unit filtration](https://github.com/eliottcassidy2000/math/blob/c4e837847694e7ae4283a45ebdc718db623ccb7a/research/beal-cayley-zeta-blind-p-primary-jacobian-jets.md) suggests reading the first depth hidden by the residue field, the [Collatz carry register](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests keeping the first zero together with its trailing coordinates, and the [marked pencil Smith comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) suggests tracking which residue balls survive, rather than only the total.
