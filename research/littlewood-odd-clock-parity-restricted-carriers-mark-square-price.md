# Exact size price of fixing the marked squares on one parity of long legs

The [even-leg divisor rule](https://github.com/eliottcassidy2000/math/blob/cfec4ca6cf684a2753f27a280b9d969441340a49/research/littlewood-odd-clock-even-leg-optimum-reciprocal-divisor.md), [odd-leg rule](https://github.com/eliottcassidy2000/math/blob/1ea37fa2c2fddea4df7fafc4403ab709d5f4c107/research/littlewood-odd-clock-odd-leg-optimum-bipartite-divisor.md), and [Shannon's square/lift distinction](https://github.com/eliottcassidy2000/math/blob/96f7607bf71fdeb48b10bcbc562835dd85b57b90/research/shannon-odd-clock-shared-bit-exact-square-and-lift-classification.md) give these exact costs for the rank-attaining, center-two shared-bit carriers:

- **Even legs, all marks of order four:** use the original width w and require the divisor to contain X+1. The original optimum can always be reached with these marks.
- **Even legs, all marks involutions:** use width **w−2** and still require X+1. If there is no eligible divisor, no such center-two carrier exists.
- **Odd legs, all marks involutions:** the unrestricted odd-only optimum always has this realization.
- **Odd legs, all marks of order four:** use the original odd-leg width, but require the divisor to **exclude X+1**. The divisor 1 is allowed.

In each case pick the maximum degree g permitted by the rule, and the exact size is 2^(2(ℓ−g)+1). The restriction is to carriers with center <z> and no extra central registers; permitting a larger center and a different mask is a separate optimization.

## The even-shore digit is a derivative

After stripping a monomial, the binary even-shore mask G is reciprocal of odd degree. It has even weight and vanishes at 1. Pair a term at position i with its mate at degree(G)−i: the two exponents have opposite parity. Thus G'(1) equals half the weight mod 2, i.e. the number of selected even distances mod 2. Each shore's all-one vector is radical. In a center-two realization its product must have trivial square, so the common marked square bit is exactly G'(1) (ℓ odd). This recovers the square constraint without having to construct the lifts first.

If the marks are involutions, G'(1)=0 means divisibility by (X+1)². The squarefree gcd D already uses one X+1, so at least one degree is spent outside D. Both G and D have odd degree (D contains X+1 and its other reciprocal orbits have even total degree), so at least **two** degrees are spent outside D. Conversely G=(X+1)²D uses exactly two extra degrees, has trivial derivative and the same squarefree gcd. For order-four marks choose G=D; its derivative at 1 is 1 by squarefreeness. The odd-rotation radical construction in the even-leg note then attains the rank bound with precisely the indicated square.

At ℓ=3 the even-only width is 1, so no center-two involutive version exists. At ℓ=9 the width is 3: the optimal order-four group has order 2¹³, while involutive marks force order 2¹⁷ (g drops from 3 to 1). At ℓ=15 the width is 7: g drops from 7 to 5, so the order increases from 2¹⁷ to 2²¹.

## The odd-leg digit is the center coefficient

For G on the odd-leg shore pairs the reciprocal degree is even. Evaluating G at 1 sees only its center coefficient, i.e. whether the antipodal leg is present. With the antipode absent, each all-one shore vector is radical; its square forces common square bit zero, since odd-leg masks have no within-shore commutators. With the antipode present the off-diagonal mask has row sum 1 and each shore radical has even coordinate sum. Consequently even if all marks square to z, the radical lifts within a shore can still be chosen as commuting central involutions: the product on any radical vector has even weight and square one. One may form the elementary preimage of each shore radical and choose an invariant linear section over z by averaging with the odd *shore* rotation. Choose the section on the second shore as the shift of the first. Their product kills exactly the two radicals and not z. This proves the order-four lifting claim and the converse requirement that G(1)=1. The degree-maximizing reciprocal divisor then excludes X+1 and can be centered directly, with no extra multiplier. For involutions the earlier bipartite lift works with or without the antipode.

This is a named-square obstruction: knowing the binary rank alone does not ensure the desired marked generator order.
