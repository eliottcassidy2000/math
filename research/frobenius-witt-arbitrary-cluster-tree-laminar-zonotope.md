# Arbitrary Witt cluster trees: exponent by laminar rounding, polynomial factor by a zonotope

This extends [Euler's nested quartet calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d2347ae59e2e9c806fa9ef08eb67e3411ec57e52/sources/frobenius-witt-nested-cluster-linear-program.md) to every fixed named ultrametric tree, with constants uniform in *all* branch lengths. It concerns the subcritical marginal without a primitive-shell cutoff; the last section gives an exact primitive threshold correction.

Let s distinct integral nodes be tested by a degree <d Haar polynomial with three coordinates over a DVR of residue order q, and assume 2s<3d. Write the pair valuations as sum of integer lengths l_C of the common nonsingleton clades C in their residue tree. Use only clades of positive length. For h_C=|C| set k_C=floor(2h_C/3). Define
```
E = sum_C l_C [2 h_C k_C − 3 binom(k_C+1,2)].
Z = sum_C l_C J_C 1_C,
J_C = {k_C} if 3 does not divide h_C, and [k_C−1,k_C] otherwise.
```
Here 1_C is the named indicator vector, and the sum defining the polytope Z is Minkowski addition. Then
```
E_Haar prod_i ||F(lambda_i)||^(−2) is comparable to q^E · #(Z intersect Z^s),
```
with constants depending only on q,s,d, not on the edge lengths or positions. If all lengths scale by the same c, the polynomial power is the rank of the indicator vectors of the clades whose sizes are multiples of three. For unequal edge lengths the actual zonotope count retains the difference.

## 1. Exact named threshold lattice

Let t_i>=0 be integer thresholds and V_I=sum_(i<j in I) v(lambda_i−lambda_j). Put
```
D(t)=max_(I, |I|<=d) (sum_(i in I) t_i−V_I).
A(t)=2 sum_i t_i−3D(t).
```
The probability of all thresholds is q^(−3D(t)). For one scalar coordinate append the diagonal threshold columns to the s-by-d evaluation matrix and take the valuation of the gcd of maximal minors. Choosing evaluation rows I uses at most d rows; any corresponding evaluation minor is divisible by the Vandermonde on I, and the first |I| monomials attain it. Divide the resulting image by or compare it to the diagonal lattice to obtain the stated exponent. Independence of the three scalar coordinates cubes the probability. No condition d>=s is needed. Expanding each q^(2v) into its positive threshold increments compares the moment to the sum of q^A(t), with coefficient factors uniformly between (1−q^−2)^s and one.

## 2. The convex envelope is computed by one leaf order

Let x range through 0<=x_i<=1 and sum_i x_i<=d. The convex envelope of I↦V_I on its allowed incidence vectors is
```
V(x)=sum_C l_C L(x(C)),
```
where L is the linear interpolation of binom(j,2) on nonnegative integers. The lower bound follows by convexity because V_I=sum_C l_C binom(|I intersect C|,2). To attain it, order the leaves depth-first so each clade is an interval. Concatenate intervals of lengths x_i along the line, and sample the lattice of integers translated by a uniform phase in [0,1). Include i precisely when its interval contains a sample. This selects every i with probability x_i; each clade count is a floor or ceiling of x(C) in the same sample, and the entire sample has at most ceil(sum_i x_i)<=d. Thus all the convexity bounds attain equality together. There is no independent sampling assumption across clades.

Set alpha_i=2/3, which is in the interior of this coefficient polytope by strict subcriticality. Since D(t)=max_x(t dot x−V(x)), the maximum of A(t) is 3 V(alpha). A threshold t attains it iff t supports V at alpha, and the slopes of L at x(C)=2h_C/3 are exactly J_C. The subgradient of the finite convex sum is the Minkowski sum of these slope segments (equivalently, use the maximum of the finite linear forms on the common interior). All slopes are nonnegative, so the domain t>=0 removes none. This gives exactly Z. Evaluating 3 V(alpha) gives E above by linear interpolation.

## 3. Uniform comparison with its lattice count

E−A(t) is the maximum violation of the linear inequalities defining Z inside t>=0, with a finite list of normals depending only on s,d. Its distance bound is elementary and uniform in the right sides: project t to a closest point y in Z. The vector t−y is a nonnegative combination of a linearly independent subfamily of active normals, with coefficient sum at most a fixed multiple of ||t−y|| (there are finitely many such subfamilies). Taking the dot product with t−y gives ||t−y|| bounded by a fixed multiple of the maximum violation. This uses zero violation for the t>=0 inequalities. The closest point exists since Z is nonempty and compact.

The zonotope has an integral base point and integer-length generators 1_C. Round each generator parameter down to an integer to get a lattice point in Z at bounded distance, with bound at most the number of clades. Hence the number of integer t with loss <=L is at most a fixed multiple of (L+1)^s times the lattice count of Z. Summing the loss-weight q^(−L) proves the upper estimate. The integer points of Z themselves supply the lower estimate. When all lengths scale by c, standard lattice boxes in independent generator directions give growth of order (c+1)^rank, and containment in a bounded box in that rational subspace gives the matching upper count.

## Checks and what survives of the primitive model

For the quartet with one triple child the parent adds 7c, the child adds 3b, and the sole generator is the child's indicator (length b). For a sextet with shared depth c and two triple children of extra depths b_1,b_2, use d>=5. The exponent is 18c+3b_1+3b_2. The three generators are the two child axes and their sum. The lattice count is
```
1+c+b_1+b_2+c b_1+c b_2+b_1 b_2,
```
by slicing the integer rectangle [0,b_1]×[0,b_2] along its successive diagonal translates 0,...,c: after the first rectangle each new diagonal adds b_1+b_2+1 sites. Exhaustively scanning all named thresholds in [0,7]^6 at c=b_1=b_2=1 gives exponent 24 and the seven maximizers 444444, 555444, 444555, 555555, 666555, 555666, 666666.

For primitive F, the exact threshold probability is instead
```
q^(−3D(t)) − q^(−3d−3D((t−1)_+)).
```
This subtracts the cases divisible coefficientwise by pi, in the same named frame. Since 0<=D(t)−D((t−1)_+)<=d, a threshold either disappears entirely or retains at least 1−q^−3 of its old mass. This is an exact finite-dimensional starting point for the shared primitive budget; the marginal zonotope theorem above does not claim the full critical primitive asymptotic.

## Archive transfers

* [Erdős #25 laminar-core sieve](https://github.com/eliottcassidy2000/math/commit/53acc26bd36227d97812308f9d27b8c02764fdec): resolve nested constraints on one ordered carrier rather than treating overlaps as independent.
* [Tournament metagraph spectral bound](https://github.com/eliottcassidy2000/math/commit/32396d625e70cee32e583b180fff0910d54af05a): the difference between a relaxation and an attainable bound matters; the interval sampler certifies the actual convex envelope here.
* [Partial-bit accumulation experiments](https://github.com/eliottcassidy2000/math/commit/4c8081701ca00fdb8a348b26015263736a04f915): count how local rounding choices accumulate without assuming that each choice adds an independent dimension. Here parent and child generators can be linearly dependent.
