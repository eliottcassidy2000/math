# The sharp triple-count envelope for arbitrary taller-indexed Pollock menus

December 12, 2026. [Proportional taller-indexed schedules](https://github.com/eliottcassidy2000/math/commit/b3383caeba3026af3efcac6fd180c14e687e2ac8) have a fixed-slope height integral. This note removes the convergence assumption, sharpening [Hadamard's taller-center arbitrary-selector bound](https://github.com/eliottcassidy2000/math/commit/88dc353090018a94f7a2c044ca343be6e9e8c6a4). It is the taller-indexed counterpart to [Kaczynski's sharp smaller-center envelope](https://github.com/eliottcassidy2000/math/commit/af3d522f36fa54236dcbce8f4a4337bfd34db10e).

For each taller paired center D, fix any 1≤E(D)≤D and singleton F(D)≥1. Use the tetrahedral indices D±a, E(D)±b, F(D), with 0≤a<D, 0≤b<E(D). No slope or regularity assumption is imposed. If F(D)≥D except on a density-zero set of centers, set τ=1; otherwise use τ=0. Define
```
A(u,r,τ) = area{(x,y)∈[0,1]²:
               u[1+r³+τ/2+3x²+3r³y²]≤1},
C_τ = integral_(0 to 1) max_(0≤r≤1) r A(u,r,τ) du.
```
The supremum over deterministic schedules of the limsup of normalized parameter-triple counts is exactly C_τ in the respective model. The upper density of **distinct** targets is at most this constant. In particular C₀<0.395, and C₁<0.317. Even two arbitrary taller-index menus cannot cover the integers; three fail if the singleton is at least the taller center outside a sparse set. These are not statements about an independently target-dependent second center or about unrestricted Pollock.

## Exact envelope and sharpness for triple counts

Take u=D³/(3X), r=E/D, x=a/D, y=b/E. The nonnegative lower-degree terms of the tetrahedral sum give the displayed inequality as a necessary condition with τ=0, or τ=1 at qualifying centers. Necessarily D≤(3X)^(1/3). On each D-slice, count integer radii using rectangular cells. The continuous allowed region in x,y is a down-set of the square with a nonincreasing boundary, so a K×K outward grid differs from its area by O(1/K), uniformly in the parameters. A cell contains at most (D/K+1)(E/K+1) radius pairs. Weighted summation uses
```
sum over D with u in [v,w] of D² = X(w−v) + O(X^(2/3)).
```
Thus fixed grids give upper bounds, and refining the grids gives the displayed integral. In taking maxima, r near zero costs at most r; for r>0 the equality boundary has area zero and the area is continuous in the parameters. This also justifies the limiting Riemann-sum passage at the endpoints. The sparse exceptional centers for τ=1 contribute o(X) pairs, using E≤D.

For the matching limsup of **triples**, prescribe stone-simple piecewise constant r approximants to the maximizing envelope on a growing sequence of height cutoffs X_j. Choose them rapidly enough that the D windows `[X_j^(1/3)/j, (3X_j)^(1/3)]` are disjoint. On the j-th window set E(D)=max(1,⌊r(D³/(3X_j))D⌋), and take F(D)=1 for τ=0 or F(D)=D for τ=1. Exact lattice counts converge to the associated area by the same monotone-grid bracketing; the positive lower-degree terms are o(X_j) uniformly. The excluded short D interval has o(X_j) triples. This builds one fixed deterministic selector whose limsup attains C_τ, not merely a different menu at every X. It does not control collisions of target values.

## The exact long-center branch of the selector

Write W=(1/u−1−τ/2)/3 and suppose 0<W≤1 (this is the terminal interval of allowable taller centers). The x cap never binds. For r>0 put z=W/r³−1/3. Then
```
r A = W^(5/6) · J(z)/(z+1/3)^(5/6),
J(z)= integral_(0 to min(1,√z)) √(z−y²) dy   for z≥0.
```
If z≤0 the slice is empty. On 0<z≤1 the quotient increases, since J(z)=πz/4. For z>1, differentiation shows its unique maximum occurs at the solution z_*>1 of
```
(z_*+2) arcsin(1/√z_*) = 5√(z_*−1).
```
To see uniqueness substitute θ=arcsin(1/√z). The ratio of the left side to √(z−1) becomes (1+2 sin²θ)θ/(sinθ cosθ), strictly increasing from 1 to infinity as θ runs from 0 to π/2. This z_* is feasible for all W≤1 since r³=W/(z_*+1/3)≤1. Thus the terminal-height optimizer has r=(W/(z_*+1/3))^(1/3), with z_*≈1.455916. This analytic description is independent of the certificate below.

## Exact outward-grid certificate

Use u-slab i/U, r-slab j/R, and the lower left corner k/K,ℓ/K of an offset cell. The inequality is monotone in u,r,x,y, so all accepted cells in a slab pair are enclosed by evaluating at their lower grid endpoints. Multiply their area by the upper r=(j+1)/R, take its maximum over j, and sum over i. The following certificate uses integer comparisons in the safe exact range of binary64. Its approximate square root is only a starting point for exact integer correction of the resulting cell count. It gives numerator 1696361846 for τ=0 and 1361422267 for τ=1, over denominator 256⁴.

```js
function verify(){
function cert(flag){
 const U=256,R=256,K=256,L=K*K,D=R**3,T=flag?D*L:0;
 let total=0;
 for(let i=0;i<U;i++){
  let best=0;
  for(let j=0;j<R;j++){
   const c=j**3,Z=2*U*D*L-i*(2*D*L+2*c*L+T),q=6*i*c;
   if(Z<0)continue;
   let count=0;
   for(let k=0;k<K;k++){
    const b=Z-6*i*D*k*k;
    if(b<0)break;
    if(q===0||b>=q*(K-1)**2){count+=K;continue;}
    let s=Math.floor(Math.sqrt(b/q));
    while(q*(s+1)**2<=b)s++;
    while(q*s*s>b)s--;
    count+=s+1;
   }
   best=Math.max(best,(j+1)*count);
  }
  total+=best;
 }
 const bound=flag?317:395;
 if(1000*total>=bound*U*R*K*K)throw Error("threshold");
 return total;
}
return [cert(false),cert(true)];
}
console.log(verify());
```
