# Rank-deficient Collatz comparison words: a quantitative count law

For independent uniform l-bit words X,Y, put Z=X+Y mod 2^l. Let J_l be the odd-step count under the shortcut map T(x)=x/2 for even x and T(x)=(3x+1)/2 for odd x. Write S_l(U)=2J_l(U)−l. The [Smith-erasure theorem](https://github.com/eliottcassidy2000/each-problem/commit/4797007f468cc51f5e86e82e92426969bfa4b937) leaves this first rank-deficient count case open.

**Result.** The three standardized counts S_l(X,Y,Z)/sqrt(l) approach three independent standard normals, uniformly on axis-parallel rectangles, with error O(log(2+l)/sqrt(l)). The difference on rectangles from three independent standardized Bin(l,1/2) counts has the same bound. Yet the full three parity words have total variation distance exactly 1−2^(-l) from independent fair words. No total variation estimate on the counts follows from the rectangle bound.

## Local conditional moments

At depth t the filtration consists of the lower t bits of each of X,Y. Each individual next shortcut parity is its next input bit plus an affine offset fixed by the lower t bits: increasing a representative by 2^t changes its t-th iterate by 3^J_t, an odd number. For the sum row, its input bit is the XOR of the two fresh bits and their carry from the past. Thus in sign coordinates the next vector is (epsilon,eta,beta_t epsilon eta), where epsilon,eta are independent fair signs conditional on the past and beta_t∈{−1,+1} is determined by that past. It has exactly zero conditional mean and identity conditional covariance. Each coordinate's partial sum is exactly a simple symmetric walk; every pair of *whole* sign words is independent since each corresponding pair of inputs is uniform. The full parity-word map is a permutation applied coordinatewise, so it maps the uniform support of size 2^(2l) bijectively onto another such set in the 2^(3l)-point parity cube. This proves the total variation formula above.

## Gaussian replacement, without a coalescence theorem

Here is a rectangle bound for fixed dimension with the same local moment assumptions, provided each marginal partial sum is a simple symmetric walk. Work in unnormalized signs. Add an independent standard normal vector G_0 to the final count vector and replace the increments by independent standard normal vectors from the last step backward. At step t there are l−t replaced increments, so the smoothed rectangle indicator is f_r(x)=Pr(x+sqrt(r)G belongs to the rectangle), r=l−t+1. The first and second Taylor terms about the actual past sum cancel by conditional moment matching.

For any third partial derivative of f_r, pick a coordinate i in which the derivative differentiates at least once. The derivative is bounded by a fixed constant times r^(-3/2) times the sum over finite boundary points a of that coordinate of exp(−(x_i−a)^2/(C r)). This follows by writing the rectangle as a product of differences of one-dimensional Gaussian cdfs and bounding each differentiated factor by its Gaussian derivative. For the bounded actual increment, shifting x by a fraction of that increment only changes the constant and broadens the envelope by a fixed factor. For the independent Gaussian replacement, condition on the increment and use the same bound uniform in the shifted center; its third absolute moment is bounded.

The past coordinate is a simple symmetric walk at time t−1 with largest atom O(1/sqrt(t)). Summing the Gaussian envelope over its integer lattice proves that the expected third-order remainder at step t is at most

    C r^(-3/2) min(1,sqrt(r/t)).

For t≤l/2 sum the bound O(l^(-3/2)); for t>l/2 sum O(1/(r sqrt(l))) over r. This is O(log(2+l)/sqrt(l)). Removing G_0 from a rectangle indicator changes expectation by O(1/sqrt(l)), because crossing a boundary confines some marginal to an interval whose expected length is bounded, and the largest marginal atom costs O(1/sqrt(l)) per lattice point. The Gaussian reference covariance (l+1)I rather than lI changes rectangle probabilities by O(1/l). The same replacement proof applied to independent fair signs gives the claimed comparison to independent binomials.

This argument works in any fixed number of rows whose binary coefficient vectors are nonzero and pairwise distinct: the fresh linear forms are then pairwise independent even if the full row rank is deficient. Deterministic odd scaling or deterministic translation of a row only changes its past-dependent offset.

## An exact third-order witness survives at finite length

The mixed third moment is E[S_l(X)S_l(Y)S_l(Z)]=Σ_(t=0)^(l−1) E beta_t. In the time expansion, if the latest time occurs once its conditional mean is zero; if it occurs twice its conditional covariance is zero. Only the same-time products remain. At l=1 the mixed moment is −1; at l=2 it is −3/2; at l=3 it is −2. The replay checks 87,381 past prefixes across depths 0–8 and compares the cumulative carry moment with direct count products at each depth. No sharp decay estimate for the carry expectation and no strong count-level TV rate is asserted. This statement concerns the fair-word comparison experiment, not dependence of positive integer Collatz orbits.

```js
(() => {
const sign=x=>(x%2)?1:-1;
function S(x,l){let z=0;for(let j=0;j<l;j++){z+=sign(x);x=x%2?(3*x+1)/2:x/2;}return z;}
let checks=0,vals=[],sum=0;
for(let t=0;t<=8;t++){
 const p=2**t,tab=Array.from({length:2*p},(_,x)=>S(x,t+1)-S(x,t));
 let moment=0;
 for(let x=0;x<p;x++)for(let y=0;y<p;y++){
 let e=Array(6).fill(0),z0=null;
 for(let a=0;a<2;a++)for(let b=0;b<2;b++){
 const i=x+a*p,j=y+b*p,v=[tab[i],tab[j],tab[(i+j)%(2*p)]];
 for(let k=0;k<3;k++){e[k]+=v[k];e[k+3]+=v[k]*v[(k+1)%3];}
 const z=v[0]*v[1]*v[2];if(z0!==null&&z0!==z)throw Error("not determined");z0=z;
 }
 if(e.some(Boolean))throw Error("moment");moment+=z0;checks++;
 }
 sum+=moment/(p*p);
 let direct=0;const C=Array.from({length:2*p},(_,x)=>S(x,t+1));
 for(let i=0;i<2*p;i++)for(let j=0;j<2*p;j++)direct+=C[i]*C[j]*C[(i+j)%(2*p)];
 if(direct!==sum*(2*p)**2)throw Error("third moment");
 vals.push([t,moment,p*p,sum]);
}
return {checks,vals};
})()
```
