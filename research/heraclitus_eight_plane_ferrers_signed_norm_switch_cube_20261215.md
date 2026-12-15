# The split-line norm fiber has a three-switch cube and a unimodular test

This extends the [determinant-cover splitting-line proof](https://github.com/eliottcassidy2000/math/blob/6674c84c4755d4d10b42a69d128f5bc8fa1a793e/research/eight-plane-det-cover-complete-saturation-by-splitting-test-line.md) and the [golden-norm Ferrers seed dictionary](../05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md). The published full quotient is (Z/2)^3. The new calculation builds a whole bank of integral testers, not a new quotient calculation.

## Three independent operations, one norm

Use the source notation: a general test line L, its inverse conic Q, and the relative-sign Klein four G. The three marked endpoints have distinct order-two stabilizers <s_i>, indexed by i=0,1,2. Fix an X restriction with twelve simple zeros in distinct free G-orbits. Reserve three of its zeros a_i, one for each of the three stabilizers. For any subset T of {0,1,2}, form Y_T by replacing a_i with s_i(a_i) exactly when i belongs to T.

For the i-th move, use a projective coordinate z in which s_i is z -> -z, and put r_i=(z+a_i)/(z-a_i). This is a rational function on Q, independent of the coordinates chosen for the other moves. Its full G-norm is 1 by pairing g with s_i g. At endpoint i the half-norm is r_i(0)r_i(infinity)=-1. At either other endpoint the two preimages are exchanged by s_i, giving half-norm +1. None vanishes or has a pole there. Thus Y_T/X=product r_i has full norm 1 and endpoint sign vector with negative entries precisely at T. The full norm remains the *same polynomial* for all eight choices, after using this normalization, not just the same branch support.

The extension argument in the splitting-line proof applies to each of the eight choices. In each free orbit there remains one simple X and one simple Y zero, no fixed point is a zero, and independent normal jets come from the two independent sextic extensions. This includes T empty: equal restrictions do not force equal sextic extensions. Each transfer goes through the connected marked equisingular parameter space of that proof. We do not assert simultaneous existence of eight test lines on the pinned algebraic surface.

## A unit-determinant bank answers every pure coordinate divisibility question

Let H be the pullback of a line and C_i^+ the three globally marked positive coordinate components. The strict section over L for choice T pairs with H in 1 by projection, and with C_i^+ in 1 if i is not in T and in 0 otherwise, by the same unbranched endpoint calculation. Transport the integral section classes to the pinned fiber along separate paths. The pairings with the marked classes do not change. For T empty and the three singleton sets the matrix, in column order H,C_0^+,C_1^+,C_2^+, is

```
1 1 1 1
1 0 1 1
1 1 0 1
1 1 1 0
```

Its determinant is -1. More explicitly, take each difference of the empty tester and a singleton tester to read that single plus coefficient, then subtract all three differences from the empty tester to read H. This proves the span of the four pure coordinate marks is primitive in integral cohomology modulo torsion, without a discriminant or prime-by-prime check for that sublattice. If a rational combination is integral, the four integral linear functionals read its four coefficients as integers. The class sum C_0^++C_1^++C_2^+ even has a tester of value 1 (choose two moves). The bank cannot dismiss mixed coordinate–exceptional halves: it does not control what these tests pair with on the exceptional classes.

## Literal Zeckendorf–Ferrers dictionary

In the earlier construction the seed row is the unique normalized representative of a principal ideal of index M in Z[phi]. For squarefree M=p_0 p_1 p_2 with three split primes, the ideal chooses precisely one of the two conjugate primes over each p_i. Changing one allocation preserves the golden norm -M, and the three changes commute. Normalization is reapplied after each move. The active seam here is the prime-ideal tag, not the area or even the norm. With labels on the two branches at each prime, the ideal choices and the geometric endpoint signs are both torsors for (Z/2)^3 under these specific moves. Choosing a basepoint identifies the cubes; it does not identify cohomology with the quadratic order.

For M=11*19*29=6061, label the two branches by roots of x^2-x-1 modulo each prime. At a row (n,B), the unique selected root is read by n-Br=0 modulo that prime. The following eight standard Zeckendorf seed rows exhibit the whole cube. A direct check uses Q=n^2-nB-B^2=-6061 and the ordinary Fibonacci greedy support with least index 2; the seed count theorem makes the list exhaustive.

| n | B | root mod 11 | root mod 19 | root mod 29 |
|---:|---:|---:|---:|---:|
|4871|3011|8|5|6|
|5083|3142|8|15|24|
|5685|3514|4|15|6|
|6253|3865|4|5|24|
|7677|4745|8|15|6|
|8444|5219|8|5|24|
|9444|5837|4|5|6|
|9855|6091|4|15|24|

The reusable test is to look for equal-invariant configurations whose **signed** read differences supply unit coordinate vectors. The corresponding candidate for the joint Hodge lattice is to compare the exceptional incidence rows of transported testers before taking differences. Until those incidences are controlled, the unit matrix above speaks only for the pure marks, not the fourfold residue or the entire cohomology lattice.
