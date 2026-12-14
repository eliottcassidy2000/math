# Three sheet directions really produce a quarter-normalized cost

The [two-axis fractional trades](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md) have half-integral costs. Three axes need not preserve that denominator. For sheets 2,3,5, take the prime-free block b=1, and index the following layers by 2-exponent, rows by 3-exponent, and columns by 5-exponent. Actual signed site mass is P=30 times the displayed array A.

    i=0          i=1          i=2
    -1 -4  5      1   4 -5     0  0  0
     1  4 -5      5 -10  5    -6  6  0
     0  0  0     -6   6  0     6 -6  0

All axis lines sum to zero, and A(i,j,k) is divisible by 2^max(i−1,0)·3^max(j−1,0)·5^max(k−1,0); this is a direct check. Equivalently let B denote the ordinary alternating unit cube on indices 0,1, and T_p denote shifting it one level in the p direction and multiplying by p. Then A=−B+T₂T₃ B−T₅ B. This writes the construction with only three elementary cubes.

The [exact realizability norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md) is the sum of sitewise maxima of the incoming-plus-outgoing absolute prefixes, divided by 8 in these array units. The three maximum-norm layers are

    i=0          i=1          i=2
    1 6 5        1  6 5        0 0 0
    1 6 5        7 10 5        6 6 0
    0 0 0        6  6 0        6 6 0

Their sums are 24, 52, 18, giving minimum normalized degree 94/8=47/4. The raw normalized degree is 43/4, so exact padding costs one full H. In actual base sites the minimum is 1410. For comparison, taking the maximum only after summing would give max(88,88,92)/8=23/2 and wrongly report a half-integer. A single axis gives the overpartition integer law; two axes allow halves; this explicit three-axis example attains denominator four.

The denominator bound in s retained axes is always 2^(s−1): at each site every candidate incoming-plus-outgoing absolute prefix sum has parity equal to A there. The sitewise maximum has that same parity, and their total is even since the signed array sums to zero. Thus the denominator bound is sharp through three axes. This is a construction, not a claim that 47/4 is the first quarter cost, nor that all higher denominators are attained.
