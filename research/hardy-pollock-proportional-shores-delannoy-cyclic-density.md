# The Delannoy dimer density is the long-shore limit of the cyclic-block density

Choose uniformly among labelled complete tripartite orientations with no directed 4- or 5-cycle, on shores (n,n,floor(λn)), with fixed λ>0. The number K of cyclic strong components divided by n concentrates exponentially at κ(λ). The balanced value is 0.334306167…, and **lim(λ→∞) κ(λ) = 1−1/√3 = 0.422649731…**, also the typical Delannoy dimer count per old shore when the third shore tends to infinity first. This matches these two limits for the density, not their error terms or arbitrary growth schedules.

## Proportionally growing shores

Use the [marked block EGF](https://github.com/eliottcassidy2000/math/blob/e29dad62c69ed0ca1f72fc6748d658f0d13fd057/research/riemann-pollock-tripartite-pentagon-period-and-egf.md). At coordinates (x,x,z) set H=2e^(−x)+e^(−z)−2−2u(e^x−1)^2(e^z−1); H_x below means the partial in just one of the first two coordinates, before setting them equal. The positive critical point solves H=0 and z H_z=λ x H_x. One may maximize 2log x+λ log z on the positive pole via the logarithmically convex sublevel for P=2uABC F from the [balanced proof](https://github.com/eliottcassidy2000/math/blob/9794235b0de46ac9ed8ebfed59bff45789d98adc/research/hardy-pollock-balanced-shores-typical-cyclic-block-density.md). Its strict curvature, and symmetry interchanging first two coordinates, force those two coordinates equal. Specifically the symmetric pole has a unique x for each z>0 by strict decrease of H in x; z H_z/(x H_x) runs continuously and strictly increasingly from zero to infinity. Indeed log x as a function of log z is strictly concave by positive definiteness of the log-P Hessian, and its slope is −z H_z/(2x H_x); the endpoint limits follow from x→log 2 at z→0 and the large-z expansion below. F is locally analytic and has nonnegative coefficients at each of these points since its denominator is strictly positive there and stays so at a slightly larger real point. Strict minimality and nondegeneracy follow just as in the balanced proof. Rounding the third exponent by a bounded amount does not change the exponential coefficient rate in the [smooth-point theorem](https://arxiv.org/abs/math/0003192).

Writing u=e^s, log exponential moment per n is the difference of the critical exponents −2log x−λlog z at u and at 1. Differentiating kills the motion tangent to the pole by criticality; implicit differentiation in the normal direction gives κ(λ)=uH_u/(xH_x) at u=1. Exponential concentration follows by using fixed small positive and negative s in Markov's inequality.

Substitute v=e^(−z) and d=(e^x−1)/v. Dividing H by v gives the exact equation
1=2d/(1+dv)+2u d²(1−v).
As z tends to infinity, d tends to the positive root d₀ of 2d₀+2u d₀²=1, hence x~d₀v. In the slope equation, −H_z/v→1+2u d₀² and −H_x→1+2u d₀. Their ratio gives λ~2z. Finally uH_u/(xH_x)→2u d₀/(1+2u d₀), which at u=1 is 1−1/√3.

## Compare with letting the third shore grow first

The [full-cut boundary swap law](https://github.com/eliottcassidy2000/abstract-structures/blob/7d96e9e703e7d4a1b8d08368ef3001e81b48a72b/concepts/pollock-local-vs-global/ferrers-cut-chain-five-slot-boundary-swaps.md) and the [pooled Delannoy census](https://github.com/eliottcassidy2000/math/blob/9325b2f76b9f8fba815d2c5e95b33ec50c60981b/research/pollock-ferrers-pooled-five-slot-limit-weighted-delannoy.md) leave only complete cut chains in this first limit. In such a chain, each swapped adjacent opposite-shore pair is one cyclic block: the third-shore vertices in the intermediate cut reverse their direction to that pair, making a directed triangle blow-up; all other vertices see this block in forward order. Unswapped letters cannot produce such a block. Hence the limiting K has the dimer distribution with weights w_j=2^j(2n−j)!/[j!(n−j)!²], j=0,…,n. The consecutive ratio is 2(n−j)²/[(j+1)(2n−j)], decreasing in j. It crosses 1 at j/n→1−1/√3, and is bounded away from 1 on either side of any fixed-width neighborhood on the j/n scale. Geometric tail bounds give exponential concentration at the same constant.

Scope: this is agreement of two iterated limits for sign-balanced majority blocks, not a uniform interchange theorem and not an arithmetic Pollock result.

## Numerical replay

```javascript
function state(z,u=1){
 const v=Math.exp(-z)
 let lo=0,hi=1
 while(1-2*hi/(1+hi*v)-2*u*hi**2*(1-v)>0)hi*=2
 for(let i=0;i<70;i++){
  const d=(lo+hi)/2
  if(1-2*d/(1+d*v)-2*u*d*d*(1-v)>0)lo=d;else hi=d
 }
 const d=(lo+hi)/2,x=Math.log1p(d*v)
 const dx=1/(1+d*v)+2*u*(1+d*v)*d*(1-v)
 return [z*v*(1+2*u*d*d)/(x*dx),2*u*d*d*v*(1-v)/(x*dx),x,z]
}
let rows=[]
for(const lambda of [0.25,1,2,4,10,20,40,80]){
 let lo=0,hi=2*lambda+2
 for(let i=0;i<64;i++){const z=(lo+hi)/2;if(state(z)[0]<lambda)lo=z;else hi=z}
 const [r,k,x,z]=state((lo+hi)/2)
 if(Math.abs(r-lambda)>1e-10)throw Error('saddle')
 rows.push([lambda,k,x,z])
}
const lim=1-1/Math.sqrt(3)
if(Math.abs(rows[1][1]-.3343061671425658)>1e-11||Math.abs(rows.at(-1)[1]-lim)>1e-11)throw Error('cross check')
return {rows,lim}
```
