# Finite cactus price loss is of order 1/m; uneven clocks cannot improve the rotating extremum

For the [exact all-depth logarithmic-mean bound](https://github.com/eliottcassidy2000/math/blob/a6aef310cf6a7f7e38a59b208e5d298523341ea1/research/project11-cactus-global-distortion-exact-logarithmic-mean.md), let V_m(K) be the unrestricted worst ratio on a cycle with at most m cheapest-edge classes, K>1 fixed, and put L=(K−1)/log K. The sharp unrestricted finite value remains open, but its distance from L has order 1/m with explicit bounds:

    2(√K−1)²/log K ≤ liminf m(L−V_m(K))
    ≤ limsup m(L−V_m(K)) ≤ (K−1)/2.

Also, if the price schedule comes from forward distances on **any** m distinct clock points, not necessarily equally spaced or circulant, its exact optimized ratio is

    (K−1) / ∑_j (K^(ℓ_j)−1),

where ℓ_j>0 are the cyclic spacings with sum one. This is maximal at equal spacing. Thus breaking cyclic symmetry by moving the clock points and optimizing all row weights cannot improve the rotating witness.

## Retain the weighted discrete correction

In the all-depth proof write ν for the cheapest-edge class masses, D for the centered logs, and fix a row. For every subset of top indices J with total mass t, the triangle sum gave

    ∑_(j∈J) ν_j D_ij ≤ t−t²/2−(1/2)∑_(j∈J)ν_j².

Order the indices in descending order of D_ij. Let t_j be their prefix masses in that order. The displayed bound equals the corresponding weighted prefix sum of the comparison row 1−t_j. The actual and comparison step functions share the same weighted partitions; linear interpolation proves their integral upper-tail comparison at every t. The centered row expectation of K^D is therefore at most ∑_j ν_j K^(1−t_j), which is a left Riemann sum on [0,1] with interval lengths ν_j in reverse order. The earlier reweighting of columns transports this bound back to the original costs. In particular

    V_m(K) ≤ max_(0=x₀≤⋯≤x_m=1) ∑_(j=1)^m (x_j−x_(j−1)) K^(x_(j−1)).

This is a compact scalar upper optimization, not assumed attainable by a price matrix. Its maximum lies in the interior when K>1 (splitting any positive interval strictly increases the sum). Writing ℓ_j=x_j−x_(j−1), differentiating at the interior knots gives

    (log K) ℓ_(j+1) = 1−exp(−(log K)ℓ_j).

This recursion is strictly increasing in its starting length, so imposing total length one determines the unique maximum.

For the asymptotic loss from the integral, let f(x)=K^x. In an optimal partition the mesh tends to zero: a uniform partition already costs O(1/m) from L, while an interval of length ℓ costs at least (log K)ℓ²/2. Uniformly on small intervals I the loss is (1+o(1))(∫_I sqrt(f'))²/2. Cauchy–Schwarz yields a loss at least (1+o(1))(∫₀¹ sqrt(f'))²/(2m); cutting into equal sqrt(f') mass realizes it asymptotically. This yields the lower constant for m(L−V_m), because the Riemann optimization is an upper bound on V_m. The equal-rotation lower construction has loss (K−1)/(2m)+O_K(m⁻²), giving the other constant.

## Arbitrary circular spacing can be solved exactly

Write ℓ_j for the forward spacing from point j to j+1. Let T_ij=K^(forward distance from i to j). The logarithmic row differences still take two values differing by one, regardless of the spacings. Under row weights a_i, write c_j=∑_i a_i T_ij for the column costs. Moving from j to j+1 multiplies every distance contribution by K^ℓ_j except that the j+1 term wraps to 1. Hence

    c_(j+1)=K^ℓ_j c_j−(K−1)a_(j+1).

Taking a_(j+1)=C(K^ℓ_j−1)/(K−1), with the stated C, gives sum weights one and forces each c_j=C (the recurrence has a unique periodic solution since the product of multipliers is K>1). For the dual bound set column weights β_j=C(K^ℓ_j−1)/(K−1). Moving the source from i to i+1 makes the analogous row score update by K^(−ℓ_i), with the newly wrapped term K^(−ℓ_i)(K−1)β_i. All dual row scores are therefore also C. This proves exact minimax with positive weights. Jensen now minimizes its denominator at equal spacing. The [atlas's named clock and gluing principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) is literal here: retain the single wrapped contribution rather than replacing the price cycle by its mean. The results concern weighted selector comparisons only, not integral descent.
