# Independent heat arms share a joint valuation vector

The [general conductor compression](cyclotomic_heat_conductor_compression_exact_visible_cost.md) leaves a compatibility constraint even for independent local fields. Here is an exact optimization over that constraint. It extends [Shannon's 5-power switch](https://github.com/eliottcassidy2000/math/commit/9becc4931de02d624fc8916a330ef8995514e0d8) and makes [Euler's two separate 89 switches](https://github.com/eliottcassidy2000/abstract-structures/commit/0590c61e859be15a241c86bb9da5110002da080f) interact.

Let K be the compositum of real fields of minimal conductors D_i=p_i^(a_i), with distinct odd primes p_i. Let h_i be the size of the signed stabilizer at D_i. For a vector e=(e_i) of nonnegative integers, define w_i(e_{−i}) as follows. Take a signed stabilizer coset at D_i. In each of its signed classes, let allowable marks be positive odd u in that class with v_(p_j)(u)≤e_j for every j≠i. Determine the least common positive weight attainable by summing allowable marks in each class; minimize over cosets. Then the exact global fixed mass is

    min_e  sum_i D_i h_i · p_i^(e_i) · w_i(e_{−i}).

The minimization is finite below any explicit feasible global budget; one such budget is the general single-conductor upper bound at D=∏D_i. A vector can be excluded immediately if sum_i D_i h_i p_i^(e_i) already exceeds that budget. Each local w_i is a finite positive-integer test up to the same budget. The formula retains actual prime-power filter valuations: minimizing each arm without a common budget need not give the right sum.

## Why mixed conductors and extra coordinates do not help

The stabilizer over D is a product by the disjoint prime-power factors. Apply Shannon's physical splitting: for each primitive D_i choose an original conductor k divisible by it and one occupied stabilizer orbit there. Project onto D_i, preserving G by replacing retained sizes kg with D_i g. One may keep one phase-lift per projected phase, or all lifts, since the orbit projections have constant fiber size. The local support is exactly one stabilizer coset. If an orbit serves several D_i, the projected costs together do not exceed the original: the pairwise-coprime odd D_i have sum at most product, which divides k. So no composite reduced conductor is needed.

At conductor D_i every g contains the full p_i-part P_i=p_i^(e_i) of G. Removing P_i leaves odd normalized marks u satisfying v_(p_j)(u)≤e_j for j≠i, and phases are the inverse signed mark classes times the same unit G/P_i there. The local common weight bounds this arm's mass below by the corresponding summand.

Conversely take optimal local representations for a fixed e and use block sizes D_i P_i u. Set G to their multipliers' lcm. It has exactly exponent e_i at p_i because the i-th arm contributes the full P_i, while all other arms were constrained not to exceed it. No constraints involve the other primes in G. Thus each block has the intended gcd and each arm's phase stabilizer is correct. Odd cyclic tournaments realize the blocks; no discarded growing counts enter the objective.

In the special case where every arm except one is a full real field, their local weights are 1 independently of e, since a single mark 1 suffices. One may set the distinguished arm's own filter-prime valuation to zero. Once its local tradeoff is tabulated, the global answer is a lower envelope of affine functions of the full-real prime-power conductor sizes, with slopes recording the valuations actually shared.

## A genuine two-arm interference at conductor 89

Take the two-signed-phase field at 89 together with the full real fields at 3^a and 13^b, a≥2 and b≥1. Euler's exact constrained check says the normalized 89-arm optimum is 39 if both 3 and 13 are allowed in its filter, attained at G=39; forbidding either raises it to 55, attainable at G=55 which avoids both. These two costs already suffice with valuation vectors (1,1) and (0,0); any larger exponents only enlarge the two real-arm costs, while any vector with a zero cannot improve the 89-arm cost below 55. The exact global cost is therefore

    min(6942 + 3^(a+1) + 13^(b+1), 9790 + 3^a + 13^b).

The G=39 choice wins precisely when 2·3^a+12·13^b<2848. For b=1 this means a≤6, for b=2 it means a≤5, and for b≥3 it never wins. There is no tie on these ranges. At (a,b)=(6,2), each arm considered separately would choose G=39, but the two charges add to 3486, so the common three-arm optimum instead uses G=55. This is exact incompatibility of separately optimized shared filters, not an obstruction to associativity or a claim about arithmetic descent.
