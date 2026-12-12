# A polynomial-size projective tournament compiler for rational hazard parameters

**Proved.** Let k=A/B>0 be fixed rational in lowest terms. There is a single deterministic named-auxiliary rule, driven by one uniform transitive tournament, that realizes the shared Beta(k,1) thinning law for every active set of size at most N and commutes with restriction of the realized active set. Its auxiliary count is
```
O_k(N^(3+2 max(1,k))).
```
This quantifies [Euler's projective gap-mixture construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797046458104209); the linear bound for [nonprojective charts](https://github.com/eliottcassidy2000/math/commit/2d0cb3c1c30d1e7529f9a332a74bdb21a8fb2092) does not by itself give this result. The polynomial exponent is an upper bound, not claimed optimal.

## 1. Gap moments: a quantitative cone certificate

Use h−1 sentinel vertices. Keeping a fixed set of a among their h gaps gives shared parameter Beta(a,h−a), for 1≤a<h. The uniform spacings have Dirichlet(1,...,1) law, and after fixing the spacings the independent uniform priorities of the active sites fall into the retained gaps independently. It suffices to match N moments of the target Beta(k,1) by a mixture of these finite beta laws.

For x∈(0,1) define the beta averaging operator on polynomials
```
T_h p(x)=E p(V_x),   V_x~Beta(hx,h(1−x)).
```
It maps degree ≤N polynomials to polynomials of the same degree, extends to the endpoints, and is invertible there: the jth moment is (hx)_j/(h)_j and has nonzero leading coefficient. The needed approximation estimate is
```
||T_h p−p||_∞ ≤ C N²/(h+1) ||p||_∞.
```
Here is why the endpoint does not cost N⁴. Apply the [trigonometric Bernstein inequality](https://doi.org/10.1016/j.jat.2012.03.002) twice to p((1+cos θ)/2) and the [algebraic Markov inequality](https://link.springer.com/article/10.1007/s00208-015-1294-9) to p'. The chain rule gives |x(1−x)p''(x)|≤C N²||p||∞. The Bernoulli entropy potential E(x)=x log x+(1−x)log(1−x) has E''=1/[x(1−x)]. Therefore the absolute Taylor remainder of p from x to y is bounded by C N²||p||∞ times
```
D(y||x)=y log(y/x)+(1−y)log((1−y)/(1−x)).
```
The bound log z≤z−1 gives D(y||x)≤(y−x)²/[x(1−x)]. Since E V_x=x and Var(V_x)=x(1−x)/(h+1), averaging proves the estimate.

For a potential separating functional p, suppose q=T_h p is nonnegative on the interior grid a/h and is nonzero. Normalize ||q||∞=1; choose h≫N² so ||p||∞≤2. By Markov's inequality q≥−C N²/h on the entire interval since every location lies at most 1/h from an interior grid point. Therefore it attains +1 somewhere, and is ≥1/2 on an interval of length c/N². Put κ=max(1,k). Under the target Beta(k,1), every interval of length d has mass at least c_k d^κ (for k≥1 the least mass is at 0, and for k≤1 the density is bounded below). Consequently
```
E_target p ≥ c_k N^(−2κ) − C N²/h.
```
It is strictly positive for h≥C_k N^(2+2κ). Separation rules out any affine hyperplane excluding the target moment vector from the convex hull of the finite gap vectors. Indeed such a hyperplane, including its constant term, would give a polynomial p nonnegative on all the gap expectations but nonpositive under the target. This establishes the size of the sentinel grid.

## 2. Clear denominators by factoring the determinant, not bounding its size

By the finite convex hull theorem choose at most N+1 distinct gaps counts a_i supporting a solution. Pad with other distinct grid counts with zero weights if needed. At degree j=0,...,N the moment equation is
```
∑_i w_i (a_i)_j = (h)_j · A/(A+Bj).
```
It has a unique rational solution on these selected counts: the matrix in the rising-factorial basis has Vandermonde determinant. Clearing the jth row by A+Bj and applying Cramer's rule shows that a common denominator of the weights divides
```
D = [∏_(j=0)^N (A+Bj)] · [∏_(i<i') (a_(i')−a_i)]
```
in increasing node order. The progression factors are distinct and divide (A+BN)! as a product. For any fixed i the differences with its successors are distinct integers in [1,h−1], so the Vandermonde product divides ((h−1)!)^N. Hence D divides m! for
```
m = A+BN+N(h−1),
```
by the multinomial factorial divisibility. Bounding D as one big integer and using D selectors would not give a polynomial-size result.

Use m extra named selector vertices. Their relative order has m! equiprobable possibilities and is independent of the sentinel spacings and all active priorities, as seen by assigning all vertices independent continuous uniform priorities. Allocate w_i m! orders to gap count a_i, and deterministically keep its chosen set of gaps (for instance the first a_i gaps). The relative positions of the selector block against the other vertices need not be read. Deleting active vertices changes neither the chosen gap type nor any surviving vertex's gap. This gives the genuinely projective restriction property. Seeing just the total order is sufficient; the uniform priorities are a proof device.

The total number of auxiliaries is (h−1)+m=O_k(N^(3+2κ)). The earlier unrestricted lower bound remains (B−1)N+o(N) when B≥2. Closing this gap, or ruling out a projective linear construction, is open here.

## Archive draws

- [Ferrers autocorrelation spacing](https://github.com/eliottcassidy2000/math/commit/9c8cfea57c193d30b570327cd8a8e0a734af8b2c): exact spacing readouts can be more useful than approximate point labels. Here moment matching is performed on complete random gaps.
- [Exceptional binomial columns and Vandermonde packing](https://github.com/eliottcassidy2000/math/commit/528f6ed4fb5664f6f586e950a7aa064c4f1cfdc0): keep the individual Vandermonde differences, since factor structure rather than absolute determinant size sets the arithmetic cost.
- [Fixed-start tournament strip gains](https://github.com/eliottcassidy2000/math/commit/d9569489a22139826798c2a7fe54c182e78d0f8a): separate chart sizes and local degrees of freedom before making a claim about a common carrier. Here the same selector and sentinel order must survive every restriction.
