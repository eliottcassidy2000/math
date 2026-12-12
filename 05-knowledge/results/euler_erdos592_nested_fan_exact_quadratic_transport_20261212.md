# Exact quadratic transport cost for the nested Darby fan

Between [the average and worst-site optima](https://github.com/eliottcassidy2000/math/commit/c79a13a0b78005982375b4874470b7a195178850), the exact squared Wasserstein-2 cost is

    min W_2² = 25/9288,   hence min W_2 = (5/6)/sqrt(258).

The key new constraint is the *regime quota*. Optimizing only the unmarked mean and tent lets the whole quarter atom move right. At the true quadratic optimum, exactly 4/172 of this atom stays pinned to supply the four-tag regime.

## Primal model and minimizing coupling

Use [Gauss's nested fan rate model](https://github.com/eliottcassidy2000/math/commit/bbfe1c92776df141b8e291424a238e0caab6ceb2). The old rate X has the masses below. At the inner end we choose a rate Y, a regime K=3 or 4 with respective probabilities 108/172 and 64/172, and require E Y≤15/43 and E g_K(Y)≥13/43. Here g_K is the best link contribution from spending omission mass first on the largest available tail levels. These conditions are necessary; to attain them use the fractional filling rule of the source. Any coupling of old and new rate laws can be extended to include the inner regime via its conditional distribution given Y.

The minimizer sends all 60/172 of X=0 to Y=4/81 in regime 4. At X=1/4, pin 4/172 in regime 4 and send 12/172 to 1/4+4/81 in regime 3. Every remaining atom uses regime 3 and moves as shown:

    X            0       1/4       1/3      1/2       2/3       3/4     1
    mass/172     60      16        36       12        24        8       16
    Y* in K=3    4/81    1/4+4/81  1/3      1/2−5/162 2/3−5/162 2/3     8/9

This matches the mean: 72(4/81)=36(5/162)+8(1/12)+16(1/9). Write t_K=3g_K−2Y. Its weighted increase above the old t_3 expectation is [72(4/81)+8(1/12)+16(1/9)]/172=6/172. Both regime-4 destinations lie at or below 1/4, where t_4=t_3. Thus E g_K=13/43. The squared cost is

    [72(4/81)²+36(5/162)²+8(1/12)²+16(1/9)²]/172 = 25/9288.

## A two-multiplier lower certificate

Every feasible coupling satisfies E(Y−X)≤0 and E t_K(Y)≥36/172. With β=5/81 and λ=13/81, minimize pointwise for each X and each K the strictly convex function

    (Y−X)²+β(Y−X)−λ t_K(Y).

The slopes of t_3 are (1,0,−1) at breakpoints 1/3,2/3; those of t_4 are (1,1/4,−1/2,−5/4) at breakpoints 1/4,1/2,3/4. In each linear segment the unconstrained minimum is X+(λ·slope−β)/2. At breaks use the left/right derivative test. In units of 1/648, the minimizing Y values are respectively

    Y*(K=3): 32,194,216,304,412,432,576
    Y*(K=4): 32,162,209,317,386,440,563.

The excess K=4 cost over K=3, in units of 1/648², is respectively

    0,1024,4163,1755,5304,6956,6383.

Therefore the cheapest way to meet the regime-4 quota of 64/172 is exactly the proposed 60 at zero and 4 at the quarter atom. The candidate attains the universal minimum of the penalized cost under the quota. It also attains equality in both moment constraints, so the β and λ penalties certify minimum of the unpenalized cost among all feasible couplings. This explicitly handles the lost four-regime mass that the relaxed mean/tent optimizer fails to supply at no extra charge.

This is an exact transport result for the nested limiting model. It does not improve [the numerical full-graph capacity gap](https://github.com/eliottcassidy2000/math/commit/b2c4283aca4c8b598da27b97c20a3dc52338d9c4) or resolve Erdős #592.
