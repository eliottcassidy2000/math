# All-order sharp moment envelopes for the frozen cohorts

The [two-moment bounds](https://github.com/eliottcassidy2000/math/blob/c62d5b6b8cc313538234c4a38e0aa2a5067122fe/research/littlewood-gilbreath-sharp-two-incoming-moment-clearance.md) extend simultaneously to every moment order. This gives a sharply quantifiable difference between recovering the whole prefix count distribution and certifying one actual crossover. For example, the 0-hit cohort first beats 1-hit at 33,331. Four moments certify this only at 45,541, five at 33,967, six at 33,347, and **seven at the exact cutoff**. The two distributions need 11 and 10 moments for full reconstruction.

## Why the same extremizers work at every cutoff

For clean-wheel clearance f(j), the order-r forward difference is (−1)^r times the probability that the first j clear and the next r all survive, by inclusion–exclusion. Hence all order-r divided differences on distinct integer knots have sign (−1)^r or vanish, by the knot insertion argument in the two-moment note.

For d known moments, choose d+1 support knots S. If the polynomial (−1)^(d+1) prod_(s in S)(j−s) is nonnegative at every allowed integer j, interpolation gives a minorant to f. If it is nonpositive everywhere, interpolation gives a majorant. Moment weights of the interpolation nodes are the expectations of the Lagrange basis. If all the weights are nonnegative, the bounds are attained. Neither support nor weights depend on the tail.

Such supports always exist. Lift the integer moment curve (j,j²,...,j^d) one coordinate higher by adding j^(d+1). Over any interior moment vector, the endpoint of each vertical fiber lies on an upper or lower facet. Each nonvertical facet is supported by exactly d+1 curve points: the difference between the last coordinate and the defining height polynomial has degree d+1, and any d+1 distinct base points are affinely independent by Vandermonde. The two facets supply the two product signs (assign upper and lower according to parity). Take limits for boundary moment vectors, using finitely many support menus. If d is at least the maximum count N, interpolation instead determines the whole law. For d=0, monotonicity gives the extreme point masses directly.

The paired-adjacent-node constraint is the same alternation seen in the [clean-bank moment inverse](https://github.com/eliottcassidy2000/math/blob/bec7956ac4dd6bacabdff2ab7cb44ed1d04b327d/research/gilbreath-inverse-clean-bank-matched-moments-force-alternating-pairs.md), but the two uses keep different statistics: here the moments belong to the entering count, not to the deletion rates.

## Exact certification table

Support at the cap-359 cut is 0,...,N for each frozen cohort, with N=11−g for the g-hit cohort. For **every** d<N in this instance, the lower support is simply {N−d,...,N}, while the upper support is {0,N−d+1,...,N}. The nonnegative Lagrange weights and product signs check this directly for all four cohorts. These particularly simple supports need not hold for an arbitrary incoming count law.

The entries below are first prime cutoffs where the lower allowed completion count for the first cohort strictly beats the upper allowed count for the second, using d known moments. A dash means not by 50,000. At each row's actual crossover, the first attained equality in the table marks the minimal sufficient number of moments.

| Cohorts | Actual crossover | d=2 | d=3 | d=4 | d=5 | d=6 | d=7 | d=8 | d=9 | d=10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 over 1 | 33331 | — | — | 45541 | 33967 | 33347 | 33331 | 33331 | 33331 | 33331 |
| 0 over 2 | 1231 | 47441 | 8317 | 3067 | 1709 | 1301 | 1237 | 1231 | 1231 | 1231 |
| 0 over 3 | 547 | 5113 | 2087 | 1181 | 811 | 631 | 569 | 547 | 547 | 547 |
| 1 over 2 | 499 | 48677 | 7127 | 2417 | 1249 | 821 | 613 | 521 | 499 | 499 |
| 1 over 3 | 373 | 4423 | 1759 | 1009 | 677 | 523 | 443 | 401 | 389 | 373 |
| 2 over 3 | 367 | 8369 | 2371 | 1117 | 709 | 521 | 431 | 373 | 367 | 367 |

## Exact replay

Use the incoming integer vectors W and prime list P from the [cap-359 moment replay](https://github.com/eliottcassidy2000/math/blob/2164d377c4bb533d84d21ea2930f694467a55340/research/gilbreath-frozen-cohorts-all-order-asymptotic-moment-expansion.md). The vectors include their unnormalized cohort sizes, so the bounds compare numbers of classes, not conditional probabilities.

```js
function bound(w,N,d,up){
 if(d>=N)return {D:1n,C:w.map((n,j)=>[j,n])};
 const S=Array.from({length:d+1},(_,i)=>up&&i===0?0:N-d+i);
 for(let j=0;j<=N;j++){
   const s=S.reduce((v,k)=>v*(j-k),(-1)**(d+1));
   if(up?s>0:s<0)throw Error("product sign");
 }
 const terms=S.map(j=>{
   const T=S.filter(k=>k!==j);
   let b=T.reduce((s,k)=>s*BigInt(j-k),1n);
   let a=w.reduce((s,n,k)=>s+n*T.reduce((v,t)=>v*BigInt(k-t),1n),0n);
   if(b<0n){a=-a;b=-b;}
   if(a<0n)throw Error("negative mass");
   return [j,a,b];
 });
 const D=terms.reduce((s,[j,a,b])=>s*b,1n);
 return {D,C:terms.map(([j,a,b])=>[j,a*(D/b)])};
}
const J=Array.from({length:12},(_,d)=>W.map((w,g)=>
   [bound(w,11-g,d,false),bound(w,11-g,d,true)]));
const F=Array(12).fill(0n);F[0]=1n;
const value=({C})=>C.reduce((s,[j,n])=>s+n*F[j],0n);
const result=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)result.push({i,j,first:[]});
for(const q of P){
 if(q<=359 || q>50000)continue;
 const a=BigInt(q-12);
 for(let j=11;j>0;j--)F[j]=F[j]*(a-BigInt(j))+F[j-1]*BigInt(j);
 F[0]*=a;
 for(const r of result)for(let d=0;d<=11;d++)if(!r.first[d]){
   const L=J[d][r.i][0],U=J[d][r.j][1];
   if(value(L)*U.D>value(U)*L.D)r.first[d]=q;
 }
}
console.log(result);
```

These statements concern the finite divisor wheel, not chances of a prime packet.
