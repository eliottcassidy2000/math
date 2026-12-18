# Explicit all-length distortion of the pinned Mersenne swap metric

[Riemann's 31-site example](https://github.com/eliottcassidy2000/math/blob/be2137f6188887a17b5167cbbee33efbee29c424/research/riemann-mersenne-marked-swap-metric-and-components.md) distinguishes cumulative repair cost from direct replacement distance. There is a uniform extremal-route family with a closed direct count. On every odd m=2r+1≥3, pin the step-one edge 0→1 and reverse the increasing list of all other exponents. Write M=2^(m−1), N=2M−1. The direct number of removed triangles is
```
D_m = ((6m−13)(M−1)+6(m−1))/9.
```
It is 31, 207, 1167, 6031, 29583 at m=5,7,9,11,13. The weighted-swap distance is the full diameter
```
W_m = (m−2)(4(M−1)/3 − (m−1)/2).
```
In this explicit family W_m>2D_m for every odd m≥9 and W_m/D_m→2 from above. The largest ratio in the family is 12231/6031 at m=11. This is not an upper bound for arbitrary pairs.

## Proof by dyadic-block overlap

The reversal is physical reflection s↦1−s, reversing the traversal so the named step-one edge stays fixed. In the increasing order the hole start in layer a is h_a=2^a−1; on its normalized midpoint coordinate u=(s−h_a)/2^a, the reflected point has coordinate c_a−u with c_a≡3·2^(−a)−2 mod N. The [interval inverse](./tournament-mersenne-rainbow-all-orders-parity-interval-proof.md) puts all chosen centers on the even coordinates u=2x, where in every layer the same set X appears:
```
X = union_(i=2,4,…,m−1) [2^(i−1), 2^i−1] ∩ Z.
```
These disjoint blocks contain k=2(M−1)/3 sites. The overlap is the number of ordered x,y in X with 2(x+y)≡c_a mod N. Since 0<x+y≤2M−2<N, the congruence fixes one actual sum. At a=0 it is M; at a≥1 it is 3·2^t−1 for t=m−a−1. Indeed doubling the latter gives the representative 3·2^(m−a)−2; the a=1 representative may exceed N but the sum itself lies below N.

At a=0, the top block [M/2,M−1] contributes its single diagonal x=y=M/2; each smaller site pairs with a top-block site in either order. Thus overlap is (M−1)/3. For a≥1 write B=2^t. If t is odd, only the block [B,2B−1] can pair, entirely with itself, giving B ordered pairs. If t is even, exactly one site must lie below B and the other in [2B,4B−1]; every eligible lower site works. There are 2(B−1)/3 eligible lower sites, giving 4(B−1)/3 ordered pairs. The t=0 case gives zero, as required. These geometric sums give total overlap 13(M−1)/9−2(m−1)/3. Subtract from mk for D_m.

Every unpinned pair changes relative order, so Riemann's weighted-inversion law gives W_m. Subtracting gives W_m−2D_m=2(M−1)/9−(m−1)(3m+2)/6, positive first at odd m=9 and thereafter by the exponential fourfold growth of M across a rung versus slower quadratic growth. For m≥15 the excess ratio (W_m−2D_m)/D_m is at most 2/(6m−13)≤2/77, less than its value at m=11. Direct evaluation of m=3,5,7,9,11,13 proves the stated family maximum.

## Direct replay

```js
function data(m,p){
 const N=2**m-1,D=Array.from({length:m},(_,i)=>2**i), h=[]; let z=0;
 for(const j of p){h[j]=z;z+=D[j];}
 return p.map((a,pos)=>{
   const f=new Uint8Array(N);let s=1;
   for(let j=1;j<m;j++){const i=(p[(pos+j)%m]-a+m)%m;
   if(!(i%2))for(let t=s+1;t<s+D[i];t+=2)f[(h[a]+D[a]*t)%N]=1;
   s+=D[i];}
   return [a,f];
 });
}
const dist=(a,b)=>a.reduce((ac,[j,f])=>ac+f.reduce((x,v,i)=>x+(v!==b[j][i]),0),0)/2;
for(let m=3;m<=15;m+=2){
  const p=Array.from({length:m},(_,i)=>i);
  const q=[0,...p.slice(1).reverse()];
  const A=data(m,p), B=[];
  for(const [j,f] of data(m,q))B[j]=f;
  const M=2**(m-1), D=((6*m-13)*(M-1)+6*(m-1))/9;
  if(dist(A,B)!==D)throw Error("direct distance at m="+m);
}

```
