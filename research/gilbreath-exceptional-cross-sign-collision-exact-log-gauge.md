# Exceptional cross-sign roots: first threshold and exact one-address gauge

Fix u∈(0,1) and finite starts R<s, with the positive numerator starting first and both initial occupied ranks zero. Among ratios also realizable at negative rank zero, let E_(R,s) be the set of a∈(0,1) where one such nonidentity ratio equals 1. Write A=a^(2^R), B=a^(2^s)=A^L with L=2^(s−R).

**The first collision is unique as a function at its first parameter** a₀=A₀^(1/2^R), where 1−A₀^(L−1)−u A₀^L=0. Below a₀ there is no collision. Moreover the gauge h(t)=1/log(1/t) gives finite measure on compact interior intervals and positive measure on a compact set in every right neighborhood of a₀. Thus the exact logarithmic dimension is one, not two. At R=0,s=1 this already touches the first full phase collision a₀+u a₀²=1.

## The branch that can cross

The [two one-tail families](https://github.com/eliottcassidy2000/math/blob/f7271108e5ec59b4d91a67572075bd6d9924efee/research/gilbreath-exceptional-cross-sign-ratio-jet-count.md) describe the whole-function quotient. In the first family the numerator is the ray from R, so its product is 1/(1−u A), whereas any denominator starting at s has product at most 1/(1−u B). This proves the ratio is strictly larger than 1 everywhere. The second family has the denominator ray at s and numerator singleton at R through s. Its ratio has the form
```
H_w(a)=(1+u A)(1−u B) · P_w(a),
P_w(a)=∏_(occupied sites r>s) (1+u^(2^j) a^(2^r)),
```
where the first possible tail rank j is 1 and advances with each occupied bit. The synchronized finite-run case introduces no extra function. All factors in P_w are ≥1; the unique minimum at every a is the empty tail. Subtracting 1 from its ratio gives exactly u A(1−A^(L−1)−u A^L), which vanishes only at a₀ by strict monotonicity of the bracket. There its derivative is strictly negative. With s=∞ the singleton and ray functions are both >1, so no collision occurs.

## The upper gauge

On compact subintervals of (0,1), the family H_w−1 is compact in the topology of analytic functions on the open unit disk. None is identically zero, because its fixed first coefficient is u at degree 2^R. Apply the [uniform analytic sublevel argument](https://github.com/eliottcassidy2000/math/blob/c9fd88f37288f7c679e5671a38265e73f71c91df/research/gilbreath-phase-mean-collision-parameters-dimension-zero.md): truncation at k sites incurs error O(exp(−c2^k)); each truncated analytic difference needs only a uniformly bounded number of intervals of lengths O(exp(−c'2^k)) to cover its relevant sublevel set. There are at most 2^k truncations, so h-cost is bounded uniformly on that compact interval.

## A compact set with positive gauge

Take a small compact interval [a₀,b] with empty-tail derivative bounded strictly below zero throughout. Force a long zero collar in the free tail. Uniform C¹ convergence to the empty-tail ratio ensures all derivatives stay strictly negative there, their absolute values are also bounded above, and all ratios are below 1 at b. At a₀ they are above 1 whenever the tail is nonempty. Fix the first bit after the collar to be occupied and let all later bits vary independently. Every tail acquires a unique simple root strictly inside the interval.

If two such tails differ first at r, their difference of products on [a₀,b] has leading signed term of magnitude ≥c u^(2^j) a^(2^r), where j≤r is the shared incoming rank. To see the lower bound, remove the common prefix product and use 1 at site r for the word with bit zero. The remaining factors beyond r in either word change the post-site product by at most O(u^(2^j) a^(2^(r+1))), fewer by a factor O(b^(2^r)) than the leading term. Increase the collar if needed. Multiplying by the common prefactor does not change the exponential scale. Thus the ratio difference has magnitude at least exp(−C2^r) throughout the interval, and the uniform upper derivative bound gives at least that separation, up to constants, between the roots. Push the fair independent tail law to the roots. A ball below the depth-k separation meets at most one prefix cylinder of that depth, of mass O(2^(−k)), giving mass O(h(t)) for diameter t. The mass-distribution principle gives positive measure. Since b can be arbitrarily close to a₀, the asserted local statement follows.

Archive transfers: [zero collars in dyadic Collatz charts](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) suggest postponing new digits without moving the marked cut; [the critical wheel switch](https://github.com/eliottcassidy2000/math/blob/4b935c9dff907abe7b95547ac06a6ee07fd26872/research/gilbreath-critical-tilt-unique-discrete-wheel-switch.md) suggests separating a sharp base crossing from uniform control of discrete extensions; [Golay centroid fibers](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) motivate counting quotient functions instead of two raw addresses. This does not give a prime-side inequality.
