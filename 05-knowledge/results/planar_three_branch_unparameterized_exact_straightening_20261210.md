# Exact p-adic straightening rule for axes and an arbitrary third branch

December 10, 2026. Extends [Euler's single-monomial unparameterized obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796907820511449) to arbitrary formal series, including arbitrarily many lower terms. The result differs from both the pinned solution lift test and the unpinned boundary-profile interpolation ladder: only the three branch sets are fixed.

Let p be odd, and let γ(x)=x+Σ_(n≥2)c_n x^n over Z/p^k, or by reduction from Z_p. A formal determinant-one automorphism preserving each coordinate axis as a set sends the graph y=γ(x) to the diagonal **if and only if**

    c_(p^v−1) = 0 mod p  for each 1≤v≤k.

The criterion is independent of how the three branches are parameterized by the sought map. In fact whenever it passes there is a tangent-identity straightener acting on the third branch by (x,γ(x))↦(x,x). Over Z_p one map works compatibly at all depths if all the listed coefficients vanish mod p. For other inputs the first failure is at p^v for the smallest failing v. No polynomial straightening or Jacobian claim is made.

## Constructive axis-preserving straightening

Use mixed coordinates (x,z) with z=Y and set

    y=z+A(x,z),   X=x+B(x,z).

Take A divisible by z and B divisible by x, of order at least two. This fixes each axis as a set. The change has determinant one precisely when A dx+B dz is closed. To send the third branch with its stated parameter, require A(x,x)=γ(x)−x and B(x,x)=0. These constraints are linear and separate by total degree.

At coefficient degree n write N=n+1. The contribution at mixed weight (i,N−i), 1≤i≤N−1, is the pair (A_i,B_i) multiplying x^(i−1)z^(N−i) in A and x^i z^(N−i−1) in B. Closure is (N−i)A_i=i B_i. On the diagonal the contributions add to the pair (c_n,0). We now solve this local linear problem.

* If N is prime to p, weights i=1 and 2 have integral closed pairs (1,N−1) and (2,N−2), spanning both diagonal targets since their determinant is −N.
* If N=p^v m with v≥1 and m≥2 prime to p, take i=1 and i=p^v. The two primitive pairs (1,N−1),(1,m−1) have unit determinant, so again all targets work over Z_p.
* If N=p^v and k<v, take weight i=p^(v−1). Both coefficients in its closure equation vanish mod p^k, so the pair is arbitrary.
* If N=p^v and k≥v, every closed weight pair has sum divisible by p: divide its relation by the common p-content of i,N−i, which is at most p^(v−1), then reduce mod p. Conversely the weights i=p^(v−1), 2p^(v−1) give integral primitive pairs (1,p−1),(2,p−2); their determinant is −p and their sums are both p, so they span exactly the integral pairs whose sum is divisible by p. Thus (c_n,0) works precisely when p divides c_n, and in that case the coefficients can be chosen integrally.

Summing these independent homogeneous terms gives the claimed formal map; inversion in the z coordinate is formal because it has identity linear part.

## Why reparameterizing the branch does not help

Suppose v≤k is the first failure, n=p^v−1. Straighten the series truncated *before* degree n using the construction above. This map is tangent to the identity and sends the truncated graph to the diagonal with x unchanged. Therefore on the actual graph the resulting third branch has the form y=x+c_n x^n+O(x^(n+1)), with the same coefficient c_n: the normal perturbation sees only the identity linear part at its first nonzero degree. Reduce to modulus p^v.

If an axis-preserving determinant-one F straightens this new branch, the form β=F*(X dY)−x dy is closed and restricts to zero on both axes. Its order-one part is zero because the linear part of F is diagonal with determinant one. Consequently the coefficient of x^n dx in β restricted to the curved branch equals its restriction to the straight diagonal: curvature affects this substitution only at degrees ≥n+1.

The latter diagonal coefficient is divisible by p. Indeed the axis conditions exclude the pure weights of total degree p^v, and the same mixed-weight closedness relation gives a sum divisible by p for each remaining weight. On the other hand, along the source branch x dy has coefficient n c_n, a unit modulo p. On the target diagonal X dY=t dt=d(t²/2) for whatever target parameter t the map chooses. Its coefficient at x^n is divisible by n+1=p^v and hence zero at this modulus. This is a contradiction. The obstruction is therefore attached to the branch arrangement, not to the choice of parametrization made in the construction.
