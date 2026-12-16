# The least projective height of an integral channel gauge

[Lagrange's negative-cycle test](https://github.com/eliottcassidy2000/math/blob/a094970d5db5fa9d5cb1471ae7d7cf42ae81b9c1/research/rh-witt-integral-channel-normalization-negative-cycle-test.md) decides when a scalar channel matrix has an integral unit-diagonal normalization at a prime. We can price the global rational diagonal gauge exactly for one projective height. The simultaneous height with its inverse is genuinely different, even for a three-channel rational example.

Let K be a rational n×n matrix with nonzero diagonal, let N=diag(K_ii^−1)K, and let S contain every denominator prime of N. Assume no negative cycle for the local weights w_p(i,j)=v_p(N_ij), ignoring zeros. A rational gauge x=(x_1,…,x_n) of S-units is feasible when diag(x) N diag(x)^−1 is integral. Its local exponents φ_(p,i)=v_p(x_i) satisfy φ_(p,j)≤φ_(p,i)+w_p(i,j). Ignore signs, which do not affect feasibility or height. Write d_p(i,j) for the least directed path weight, including d_p(i,i)=0 and +∞ when unreachable.

## One-sided height has an exact least gauge

Subtract min_i φ_(p,i) at each p, which is a common projective scale. Set
```
q_(p,i) = max_j (−d_p(i,j)).
```
Every normalized feasible φ is componentwise at least q: for each path, 0≤φ_(p,j)≤φ_(p,i)+path weight. Also q is feasible since d_p(i,t)≤w_p(i,j)+d_p(j,t). Its minimum is zero: otherwise subtracting its positive minimum would violate the just-proved lower bound. Thus x_i=product_p p^(q_(p,i)) is a primitive positive integral vector, and
```
min h([x_i]) = max_i sum_p q_(p,i) log p .
```
Here h is logarithmic projective height. This is a minimum over rational gauges, not a norm-product conjecture: for normalized S-units the height is exactly the log of the largest integer coordinate. Allowing extra primes in x cannot improve it, since their primitive exponents add nonnegative terms and the S constraints are unchanged. Inverting the gauge reverses every edge weight's direction in the inequalities, so the least possible h([1/x_i]) is the same formula with q computed in the transposed weight graph. These two least vectors need not be realized by the same gauge.

## A sharp three-prime obstruction to simultaneous minimization

Take
```
K = [[30,225,0],[0,30,100],[36,0,30]],   S={2,3,5}.
```
The nonzero off-diagonal entries of N are 15/2, 10/3 and 6/5 in the oriented positions 1→2,2→3,3→1. At each of the three primes it has one edge of weight −1 and two edges of weight +1. All local cycles pass. The least vectors at 2,3,5 are respectively (1,0,0),(0,1,0),(0,0,1); for the inverse they are the cyclic shift. Therefore each projective height separately has minimum log 5, for instance using (2,3,5) for the forward minimum and (5,2,3) for the inverse's own coordinate vector.

However
```
min_x max(h([x]),h([1/x])) = log 10 .
```
Suppose both heights are strictly smaller. Normalize exponents to have minimum zero at each prime. The spread at 5 is exactly one: it is at least one because of the negative edge, but spread two would force height at least log 25. At any vertex, having a positive exponent at 5 must force zero exponents at 2 and 3; otherwise the corresponding coordinate gives height at least log 10. Having a zero at 5 likewise forces *maximal* exponents at 2 and 3, by applying the same argument to the inverse. Hence at primes 2 and 3 the sets of maximal vertices must coincide with the same complement of the 5-maximal vertices. But the negative edge at 2 forces vertex 2 to be strictly below vertex 1, while the negative edge at 3 forces vertex 2 to be strictly above vertex 3. Under the asserted two-level condition vertex 2 must be both nonmaximal and maximal, an impossibility.

For attainment take exponent vectors (1,0,0) at 2, (1,1,0) at 3, and (0,0,1) at 5. They meet all inequalities (the two other edges at each prime have weight +1). This gives x=(6,3,5); the primitive inverse vector is (5,10,6). Their largest coordinates are 6 and 10 as claimed. Exhaustive checking over normalized exponent vectors with entries 0,…,3 confirms the explicit minimum, but the lower bound is unrestricted.

No channel rank or principal determinant changes under this similarity. The obstruction comes from insisting on one rational marked gauge with two opposing archimedean height bills; a separate optimum at each end does not give that. Compare the [finite two-Witt-slot weight-ideal transport](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f4b2efb8e19959c7c2552feaa7c05b644873de5f/sources/heraclitus_project03_witt_primitive_shear_transverse_weight_contact.md): it is a different operation on actual ideals. Neither gives an all-place absolute-shtuka comparison nor an RH height estimate.
