# The endpoint-localizing quartic sharpens the four-hole width fence

The [positive box projection](https://github.com/eliottcassidy2000/math/blob/c34cfb8ef92a9d060856381df8da5824faaf2b07/research/gilbreath-octic-positive-box-geometry.md) turns octic cancellation into a degree-four moment problem. Its squared Legendre test gives b≥(72/5−o(1))xz when x+z=o(b), where P=8b. That estimate uses only the moment Gram matrix. Use the endpoint-localizing matrix from the [finite all-shape test](https://github.com/eliottcassidy2000/math/blob/59703d957a28203732989fb577aef04689d2fb58/research/gilbreath-all-four-hole-octic-exclusion-524288.md) as well. The new translation-free fence is
```
b ≥ (15.6101878163… − o(1)) xz.
```
This is a necessary asymptotic bound in the frozen model, not an octic construction at equality.

## Complementary quartic certificates

Normalize the full pair bank to [−1,1] with coordinate s and let t be the normalized center of the positive box. Normalize t to the interval if it is O(1/b) outside. The box has mass 8xz, and for every polynomial here its demand is 8xz times its value at t, up to o(b), by the support diameter, the signed lone correction O(x+z+1), and the first-moment bound xz=O(b). Riemann summation gives b times the uniform mean of each polynomial, with O(1) error. Missing positions only decrease the available integral of a nonnegative test.

The ordinary test is the squared reproducing kernel for polynomials of degree at most two under the uniform probability on [−1,1]. With w=t², its ratio of value at t to uniform mean is
```
A(w) = 9/4 − (9/2)w + (45/4)w².
```
For a second nonnegative quartic, use (1−s²)L_t(s)², where L_t(s)=3/2+(15/2)ts is the degree-one kernel under the weighted measure (1−s²)ds/2. Its weighted kernel norm is L_t(t), so its value-to-mean ratio is
```
B(w) = (1−w)(3/2+(15/2)w) = 3/2+6w−(15/2)w².
```
The rectangle demand must pass both tests, hence b≥8xz·max(A(w),B(w))−o(b) uniformly. The difference equals (3/4)(25w²−14w+1), with roots (7±2√6)/25. The maximum decreases along A up to the first root; between the roots B is concave and the smaller endpoint value is at the first; after the second A is increasing. The universal minimum is therefore at w_*=(7−2√6)/25 and equals B(w_*)=1.951273477… . Multiplying by eight proves the bound.

## First open width: exact state of the moment search

At P=1,048,576, applying both endpoint-localized and ordinary Gram matrices to both candidate subsets gives exactly **372,494** surviving translations out of 9,197,236 integral-jet translations (71 parity/sign/gap records). Only three gap pairs survive, with counts:
```
(16,320)  194948
(32,192)  151804
(64,128)   25742
```
This eliminates the long (1,16384) case remaining in the [single-positive-quartic screen](https://github.com/eliottcassidy2000/math/blob/838f428ebcee257af36e8181eabac42e1d2d9d2a/research/gilbreath-octic-all-shapes-newton-christoffel-cutoff.md). The finite test does not impose existence of a 0/1 subset.

For replay, use the exact filter and positivity routines of the finite all-shape test, run at b=131072, increment a counter keyed by x,z immediately when both calls to positive succeed, and compare with the table. I also tested the distinct-site lower bounds on the second and fourth central moments of each subset; they eliminate none of these survivors. Those bounds follow by picking the r nearest distinct integers to the center and translating their consecutive set to its symmetry center. The next missing ingredient is stronger 0/1 support information, not another plain positivity matrix at the same moment degree.
