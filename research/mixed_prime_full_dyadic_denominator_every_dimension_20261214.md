# The full dyadic denominator occurs in every number of sheet directions

For s>=2 distinct sheet primes, the normalized degree denominator 2^(s−1) is always attained. This extends the [three-axis witness](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md). It holds for *any* prime choices and doesn't require a search. It does not minimize the first occurrence of the full denominator.

Partition the s axes into two nonempty sets I,J, and let a,b be their respective prime products. Write B for the unit alternating cube on levels 0,1; its value at e is (-1)^sum(e). Let T_I mean translating the cube by one along every I-axis without changing its weights, and similarly for T_J. In array units after division by the product of all sheet primes, use

    A = −B + (−1)^|I| a T_I B + (−1)^|J| b T_J B.

Every axis line sums to zero in each cube separately. The factors a,b ensure divisibility at the new level 2 in every shifted axis, so A is legal for the [exact padding norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). Its minimum normalized degree is exactly

    1 + a + b − 1/2^(s−1).

## One shared center accounts for the whole fraction

On a given axis, the unit cube contributes its weight to the outgoing prefix at the lower end, and the negative of its weight to the incoming prefix at the upper end. It contributes nothing to the other prefix or outside its support. After factoring out the common checkerboard sign (-1)^sum(e) at a site, the three cube weights are −1,+a,+b where present. Thus the absolute prefix budget in any direction is the sum of the absolute grouped weights, with the grouping determined by whether each cube uses that site as its lower or its upper end.

With just one cube present, this pays its full absolute weight. Where the base cube meets just one shifted cube, choose any axis in the shift. One cube uses the upper end and the other the lower, so the sitewise maximum pays the sum of their absolute weights. The two shifted cubes meet only at the all-ones site, which is also on the base cube. There, any I-direction puts +a alone on the lower end and groups −1,+b at the upper end; any J-direction puts +b alone at the lower end and groups −1,+a at the upper end. Both give a+b−1, exactly two below the uncancelled budget. Hence the norm before division by 2^s is 2^s(1+a+b)−2. The numerator of the reduced fraction over 2^(s−1) is odd.

For sheets 2,3,5 with I={2,3}, J={5}, this recovers 47/4. With 2,3,5,7 and I={2,7}, J={3,5}, it gives 239/8. By contrast, extending any one witness by a forced binary factor leaves its denominator unchanged: the opposite signs above ensure one common center is genuinely shared by all the axes.
