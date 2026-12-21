# Optimal spoke weight on every prism dual

Extend [Euler’s pentagonal benchmark](https://github.com/eliottcassidy2000/math/blob/3a73536b411747f7a6d38736fd0784d56e787325/research/euler-gilbreath-seven-label-pentagonal-bipyramid.md) and the [prism/cube leading constants](https://github.com/eliottcassidy2000/math/blob/c2478b9c073c8e0d1b82a278c3f262e7323e04e6/research/gilbreath-thin-shore-five-six-label-prism-cube-sharp-torsion.md). For the n-gonal bipyramid, n≥3, optimize the weighted tree polynomial over all nonnegative assignments of total weight S. Then the optimal assignment is constant on spokes and constant on rim edges. Let u_n be the fraction of the total weight on spokes. It decreases strictly with n, stays above 1/3, and has
```
u_n  = 1/3 + 2/n + O(n^−2),
a/b  = 1/4 + 9/(4n) + O(n^−2),
τmax = (S/n)^(n+1) · (n/12) · (4/3)^n · (1 + 3/n + O(n^−2)).
```
Every n has an exact one-variable root equation given below. In the finite thin-shore construction this gives an attained leading coefficient for this prism family, not a global comparison against all graphs or a cyclicity assertion.

## Exact factorization and monotonicity

The weighted tree polynomial is the determinant of a reduced Laplacian. Its logarithm is concave on the connected region, and strictly concave along distinct positive reduced Laplacians. Average over automorphisms to get constant spoke weight a and rim weight b. Laplacian entries recover the edge weights, so the resulting strictly positive optimum, proved below, is unique even before restricting to symmetric assignments.

Write u=2a/(2a+b), so a=uS/(2n), b=(1−u)S/n. The normalized nonconstant-rim eigenvalues are
```
u + 2(1−u)(1−cos(2πj/n)),    1≤j<n.
```
The two other eigenvalues are na and (n+2)a. Thus
```
τ = (S/n)^(n+1) · n u²/4 · ∏_(j=1)^(n−1) [u + 2(1−u)(1−cos(2πj/n))].
```
Put χ(u)=(2−u+√(u(4−3u)))/2 and r(u)=(1−u)/χ(u). Each bracket factors as χ(1−r ζ^j)(1−r ζ^−j), where ζ is a primitive n-th root. Include j=0 then divide by its bracket u, using ∏(1−rζ^j)=1−r^n, to get
```
τ = (S/n)^(n+1) · (n u/4) · χ(u)^n · (1−r(u)^n)^2.
```
The unique optimum solves
```
0 = D_n(u) := χ'(u)/χ(u) + 1/(n u) − 2 r(u)^(n−1) r'(u)/(1−r(u)^n).
```
This is the normalized derivative of log τ. It is strictly decreasing by the original eigenvalue product (one log u term already gives strictness). At u=1 its one-sided value is (1−n)/n<0, from the sum of the rim Laplacian eigenvalues 2n. At u=1/3, χ'=0 and the other terms are positive: r'<0 follows from r+r⁻¹=(2−u)/(1−u), strictly increasing in u with 0<r<1. So the optimum is interior and above 1/3. For fixed u in (0,1), the two positive corrections to χ'/χ strictly decrease as n increases. It follows that the zero u_n strictly decreases. The correction tends to zero uniformly on compact subintervals, and the only critical point of χ in (0,1) below u_3 and above or at 1/3 is 1/3. Thus u_n→1/3.

At u=1/3, χ=4/3, (log χ)''=−3/2 and r=1/2. For every optimal u_n the last term is exponentially small, since u_n≥1/3 and r decreases. The root equation now gives u_n−1/3=2/n+O(n⁻²), by Taylor expansion and the nonzero second derivative. This translates to a/b as stated. In the log of the optimum the log u term adds 6/n, the n log χ term subtracts 3/n, and the root-of-unity correction is exponentially small. This proves the value asymptotic.

At n=4 this recovers the uniform octahedral optimum. At n=5 it recovers the exact spoke-to-rim ratio √10/4. In primal terms, alternating face labels along the even subdivided routes realizes the reduced bipyramid Laplacian. For fixed n, rounding weights to integers changes the determinant by O(S^n); the total colors are m=2S+2 (2n primal vertices, 3n routes, n+2 face labels). This connects two different cycles: the rim Fourier modes govern the continuous optimum, while the primal named face incidence determines which integral lattice it realizes. It asserts nothing about consecutive-prime gaps.

## Numerical replay of the exact equation

```js
function D(n,u){
 const q=Math.sqrt(u*(4-3*u)),v=(2-u+q)/2;
 const dv=(-1+(2-3*u)/q)/2;
 const r=(1-u)/v,dr=-1/v-r*dv/v;
 return dv/v+1/(n*u)-2*r**(n-1)*dr/(1-r**n);
}
function optimum(n){let a=1/3,b=1;for(let i=0;i<60;i++){
 const u=(a+b)/2;if(D(n,u)>0)a=u;else b=u;
}return (a+b)/2;}
if(Math.abs(optimum(4)-2/3)>1e-12)throw Error("octahedron");
const u=optimum(5);if(Math.abs(u/(2*(1-u))-Math.sqrt(10)/4)>1e-12)throw Error("pentagonal");
let old=1;
for(let n=3;n<=2000;n++){
 const u=optimum(n);if(!(u>1/3&&u<old))throw Error(n);old=u;
}
if(Math.abs(2000*(old-1/3)-2)>0.015)throw Error("first correction");
```
