# Exact count for bounded-codimension Witt punctures, and the spread equality case

[Cauchy's private-budget hyperplane test](https://github.com/eliottcassidy2000/math/blob/4a33725916ca27f979a7c80e42e7f733750b0bbc/research/project11-witt-hyperplane-repair-with-multiple-private-marks.md) extends to arbitrary common bank size. Its exact obstruction has a closed form when the genuine punctures have bounded codimension.

Work over a supplied finite unramified truncation, with residue size q. All punctured products are P_i=V_i A in one target P=VA. Work in the effective mark space D=V/(pV+U), where U is protected in every V_i. Let n=dim D, let L_i be the residue image of each V_i, and assume codim L_i≤c. For 1≤c≤s<n, the **least possible number of genuine punctures that can defeat s common marks** is

    N(q,s,c) = ceil((q^(s+1)−1)/(q^c−1)).

The lower bound applies even to punctures whose private repair costs are smaller than their codimensions. The sharp family can be chosen with every codimension and private repair cost equal to c, inside a single normalized wide rank-one trace chart, at every finite precision. For c≥s+1 and n≥c, one puncture can already defeat s; the interesting regime is c≤s. A bound on private repair cost alone is not assumed to be a bound on codimension.

## Exact criterion in the tight case

Call a puncture tight if its least private repair count equals codim L_i. A residue mark span W then repairs i exactly when W+L_i=D. Sufficiency is Nakayama with the actual product. For necessity, if W+L_i is proper and passes, a basis modulo L_i would repair with strictly fewer than codim L_i marks. The criterion needs tightness only for this reverse implication.

Put T_i=L_i^⊥⊂D*. An s-space W spans with every L_i exactly when W^⊥, of dimension n−s, avoids all the nonzero vectors in every T_i. Thus for tight punctures their union of projective dual points is the exact blocking set. For arbitrary punctures, avoiding it is still sufficient.

## Sharp count

Write [m]_q=(q^m−1)/(q−1). A union of fewer than [s+1]_q projective points in D* cannot block every (n−s)-space. Build an avoiding space from 0: at each step the images of all listed points still occupy fewer directions than the quotient has, until the avoiding space has dimension n−s. Each T_i supplies at most [c]_q points. This proves the lower bound.

For sharpness take an (s+1)-space B⊂D*. Every (n−s)-space meets B. Cover B by precisely N(q,s,c) c-spaces and take their annihilators. Here is the direct covering construction (the classical q-covering number C_q(s+1,c,1), as in [Etzion–Vardy](https://www.aimsciences.org/article/doi/10.3934/amc.2011.5.161)):

- For m=dim B=c, one block suffices.
- For m≥2c, write B=X⊕Y with dim X=c and identify Y with F_(q^(m−c)). Embed X linearly in that field. The q^(m−c) graphs x↦a x cover each vector whose X coordinate is nonzero exactly once. Recursively cover Y. The point-count ratio increases by exactly q^(m−c) on passing from m−c to m.
- For m=c+b, 0<b<c, quotient by a common (c−b)-space. The quotient is 2b-dimensional and the q^b+1 F_(q^b)-lines in F_(q^b)^2 form a spread. Their inverse images are c-spaces covering B. This is the ceiling of the point-count ratio.

For a literal Witt fixture take extension degree 2n+3, U of rank n+2 containing 1, and V of rank 2n+2 extending U. A unit α in U's trace annihilator exists by perfect trace and lifts through every precision. Use A=R_m α as the trace-adjoint image of a rank-one comparison killing U. Multiplication by α identifies products with their mark banks, giving tightness. Lift each L_i as a direct summand in V/U by choosing a basis. This realizes the cover without changing the lift between punctures.

Over F₂ with c=2, two, three, and four shared marks can first be defeated by 3, 5, and 11 punctures, respectively. The middle number is the five lines of a spread of the 15 projective points in a four-dimensional binary space; the last uses the recursive construction rather than a spread in dimension five.

## Equality rigidity when c divides s+1

If N(q,s,c) punctures defeat s marks and c divides s+1, the dual union must contain exactly [s+1]_q points, every annihilator has dimension c, and their nonzero point sets are disjoint. In fact their union is the projective point set of a single (s+1)-space: the annihilators form a spread there. Here is an elementary form of the minimum blocking set argument (the Bose–Burton equality case).

Set k=n−s. If k=1, every point is demanded and there is nothing to show. Otherwise greedily choose an avoiding (k−1)-space K; at each preceding stage the quotient has dimension ≥s+2. Project modulo K. Each projective direction in the (s+1)-dimensional quotient must have a listed point above it because its inverse image is a k-space. The cardinality forces exactly one. Choose a linear complement so the listed points are the graph of a homogeneous function g from that complement to K.

For each 2-space Z in the complement and each hyperplane J⊂K, consider the graph of g on Z modulo J, inside the projective plane on Z⊕(K/J). Its q+1 points meet every line: a line not through the vertical point lifts to a k-space in Z⊕K, and one through the vertical point contains a unique domain direction, which already has a graph point. A blocking set of q+1 points in a projective plane must be a line. Otherwise take a secant with ≥2 of its points but not all points of the line; a missing point on that secant has q other incident lines, demanding at least q points off the secant, impossible. The graph is not vertical, so g restricted to Z is linear modulo J. Intersect all J to conclude g is linear on every 2-space, hence linear. This proves the asserted form of the union. Equality rigidity follows for any failed family, not only a family assumed tight in advance.

## Separate archive moves

- [Primitive binary-necklace layers](https://github.com/eliottcassidy2000/math/blob/73f66e160bc93af05bd1ea77d22e7061e2602a50/05-knowledge/results/lagrange_erdos1209_primitive_layers_binary_necklaces_order_profiles_20261212.md): the exact objects partition before a count is legitimate. Here disjointness at equality is forced, not a description of arbitrary covers.
- [Fixed-conductor balanced probe support](https://github.com/eliottcassidy2000/math/blob/e8e44444d226fad6fa1803c9c2be31661da1890a/05-knowledge/results/grh_three_axis_balanced_fixed_conductor_21_or_23_20261210.md): an optimum changes once the real admissible set is retained. In this case admissible mark spans are the subspaces avoiding true product obstructions, rather than a list of independent determinant factors.
- [Square-zero simplex packing](https://github.com/eliottcassidy2000/math/blob/cc2a741b7e14507a9c46ac57073bcbaa3937e8a3/05-knowledge/results/fermat_square_zero_jet_slopes_discrete_and_continuous_simplex_packings_20261212.md): the realization of a packing geometry matters, not just a cardinality bound. Here one rank-one lift realizes the full finite-geometry cover.

A fixed-prime result, not a common choice across primes.
