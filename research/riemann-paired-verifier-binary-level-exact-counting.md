# Count fixed-excess covers at a binary demand on bounded-width swap graphs

The [binary-level feasibility result](https://github.com/eliottcassidy2000/math/blob/7630e66c7e404e25707e68e9ba5b1bba74a4b6d0/research/riemann-balanced-verifier-height-functions-without-matching.md) separates finite height profiles from potentially huge component minima. That decomposition can **count** all labeled integer multiplicity vectors of cost 2k+d at a binary-encoded k, for any fixed excess d and fixed treewidth of the paired swap graph, with a supplied decomposition. The components may be unbalanced and need not have matchings. There is no need to enumerate their eventual residue periods. At slope two this also counts optimal covers after first finding the smallest feasible d≤2. The construction applies to paired swaps and two reference shores, not arbitrary unpaired comparisons.

## The bounded part of a cover

Choose the X-shore excess a∈{0,...,d}; its total is k+a, while Y totals k+d−a. Each paired comparison xy imposes
```
−(d−a) ≤ x−y ≤ a.
```
Hence after subtracting the minimum separately in each connected component, all coordinates are at most d times its diameter. As in the height-profile DP, a fixed-width bag stores the present heights, the two forgotten shore sums (each O_d(P²)), and a flag that some coordinate is zero. Count every normalized profile once. A convolution of the component tables gives the number of profile tuples at each total pair (b_X,b_Y); there are polynomially many possible pairs. The unknown common minima t_i then contribute (p_i,q_i)t_i for the component shore counts p_i,q_i, with p_i+q_i>0.

For one normalized profile tuple and fixed a, put c=2a−d−(b_X−b_Y). To count compatible minima it remains to extract
```
[z^(k+d−a−b_Y)] [y^1] sum_(t,h) z^(sum_i q_i t_i) y^h,
sum over t_i,h≥0 integral with sum_i (p_i−q_i)t_i = c h.
```
A negative requested z exponent gives zero. The homogenizing variable h is an auxiliary exact marker. The right side is a lattice-point series of a pointed cone cut out by one homogeneous equality.

## A universal denominator of polynomial degree

The cone lies in the nonnegative orthant. Its primitive extreme rays have one nonzero coordinate if that coordinate's row coefficient is zero, or two nonzero coordinates balancing opposite nonzero coefficients. The two entries in the latter case are the absolute opposite coefficients divided by their gcd. Thus rays with h=0 have positive z-degree at most H=2P²+1: their t entries are at most P, and degree zero would give both shore masses zero, impossible for a nonzero such ray. Rays with h>0 may have z-degree zero but every coordinate in them is O_d(P²), since |c|=O_d(P²). Their z-degrees are O_d(P³).

For the denominator argument, triangulate the cone into simplicial cones on its existing rays (intersect with the simplex of coordinate sum one and triangulate that polytope). Inclusion–exclusion over the cones and their intersections avoids duplicate lattice points. There is no need to run this triangulation algorithmically. In a simplicial cone every lattice point is uniquely the sum of an integral point in the half-open fundamental parallelepiped and nonnegative integer multiples of the primitive rays: take floors of the independent ray coefficients. Its series therefore has one geometric-series denominator per ray. Upon extracting y^1, any ray of positive h is used at most once, and all rays of h=0 contribute factors (1−z^j) with 1≤j≤H. The height-one coefficient is consequently a rational function whose denominator divides
```
D_P(z) = product_(j=1)^H (1−z^j)^(P+1).
```
The parallelepiped contributes z-degree O_d(P^4), by summing the degrees of at most P+1 rays. Multiplying by the common denominator adds at most deg D_P=O(P^5) to the numerator degree. Including the O_d(P²) profile shifts and summing over a and over profiles does not alter the denominator or the polynomial numerator bound. The series starts at k=0; any finite initial polynomial corrections from shifts are also of polynomial degree.

## Compute coefficients without enumerating the cones

Compute the first polynomially many coefficients by direct bivariate DP: for each component multiply its finite profile polynomial by the geometric series in its two shore counts, truncating both coordinates at the desired polynomial bound. Since p_i+q_i>0 every such truncated geometric series is finite, including for isolated vertices. Sum the chosen diagonal coefficients over a. Multiply this initial segment by D_P to recover the full numerator, using the established degree bound. Compute a coefficient at arbitrary binary k by recurrence powering (polynomial exponentiation modulo the reversed denominator).

This is a bit-polynomial algorithm, not only a bound on arithmetic operations. Let N=deg D_P. Coefficients of 1/D_P through index k are bounded by binomial(k+N,N): forget the weights of the geometric-series variables and count nonnegative vectors of total at most k. The coefficients of D_P have total absolute value at most 2^N. Therefore any coordinate sequence of the powers of the companion matrix, with its unit-vector initial data, has values of bit length polynomial in N and log(k+1), using the same rational recurrence bound. Binary powering uses O(log k) such matrix or polynomial operations with polynomial-size integers. Initial cover counts likewise have polynomial bit length at polynomial demands.

This keeps the unbounded common minima only in the low-dimensional rational series; the comparison geometry is compiled from finite height profiles. It extends the [binary optimality certificate](https://github.com/eliottcassidy2000/math/blob/114035f82a074861f73d21a86af6b941c7aedef8/research/two-edit-binary-level-optimality-certificate.md) in a different direction: it gives exact degeneracies of the low-excess fiber, not just the optimum value or a witness.
