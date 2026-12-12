# Directional color bias localizes a silent swap in the vertex order

Fermat, 2026-12-12. [Weil's weighted two-edit result](https://github.com/eliottcassidy2000/math/commit/05b3096d28e6373030ea3802c891924851198b10) keeps the color weights invariant under reversal. Instead choose the colors on the forward pairs i<j independently with a weight vector w which need not be invariant under the endpoint-reversal involution iota. Define

    A = sum_c w_c²,  B = sum_c w_c w_iota(c),  r = B/A.
    A−B = (1/2) sum_c (w_c−w_iota(c))².

Thus there is one exact matrix comparison for outside vertices and a different one for vertices between the swapped pair. Assume a finite fixed palette, all masses bounded below by a positive constant, and a fixed positive edit number k=2j+epsilon. The closing factor gamma is the total reversal-fixed weight when epsilon=0 and its complement when epsilon=1; assume gamma is positive. In particular for ordinary tournaments this covers all fixed odd k.

## Exact marked transfer

For swapping vertex a with vertex b>a, put d=b−a−1. There are n−2−d outside vertices, each contributing zero or two edits with equality probability A. The d vertices strictly between the swapped vertices instead need the two colors to be reversals of one another, with equality probability B. The probability of a k-edit swap is exactly

    gamma [z^j] (A+(1−A)z)^(n−2−d) (B+(1−B)z)^d.

The internal swapped pair contributes exactly the closing parity epsilon. This transfer is an identity on marked pair rows, not merely a limiting statistic.

## Remove the marks and distinguish the scales

Condition on existence of a silent k-edit relabeling. With probability 1−o(1) it comes from one unique swap. In fact other permutations and overlapping swap events contribute at most a fixed power of n times mu^(2n−O(1)), where mu=max w_c. For two swaps, discard their support and the finitely many mismatching outsiders. There remain at least two comparisons per outsider whose equality graph is a forest; a forced child, possibly after reversal, has probability at most mu. For other permutations with support three or four the unordered-pair orbit deficit is at least 2n−O(1); for larger support use the standard s(2n−s−2)/4 deficit bound and concavity to sum the tail. Removing the k changed positions from each equality system leaves a forest with deficit at most k less. Since mu²<A uniformly for the stipulated masses, these errors are negligible against even the adjacent-swap contribution. This justifies conditioning on the unmarked existence event.

The conditional gap law is consequently given asymptotically by the normalized marked transfer above, multiplied by the n−1−d possible positions. In particular:

- If n(1−r) tends to a finite lambda, then d/n has density proportional to (1−x)exp(−lambda x), 0<=x<=1. This includes the triangular density of two uniform vertex positions at lambda=0.
- If n(1−r) tends to infinity, the gap distribution is asymptotically geometric with parameter 1−r, in total variation (the geometric variable starts at 0). Thus a fixed reversal bias makes gaps bounded in probability; a vanishing bias with n(1−r) tending to infinity instead gives (1−r)d -> Exp(1).

To see both, divide the marked coefficient by A^(n−2) r^d. The residual coefficient is the j-th elementary symmetric sum of mismatch odds, with n−2−d entries (1−A)/A and d entries (1−B)/B. For fixed j it is uniformly comparable to n^j. When r→1, it is asymptotic to the all-outside value uniformly in d. The finite-lambda result is then a Riemann sum. In the localized regime the geometric envelope puts all mass at d=o(n), on which the residual coefficient is asymptotic to the all-outside value even if r stays away from one. Summing gives scale n/(1−r) for the effective pair count instead of n².

For ordinary direction bits with forward probability (1+h/sqrt(n))/2 the finite-lambda tilt is lambda=2h². So the marked order survives forgetting the labels through a macroscopic gap law at the inverse-square-root bias scale. At fixed forward probability not equal to one half the new law is genuinely concentrated near the diagonal of the marked matrix. The effect uses the antisymmetric part of the weight vector, unlike the reversal-invariant color-bias crossover. This does not assert an absolute-shtuka descent relation.

```js
const configs=[{w:[2,5],f:0},{w:[3,5,7],f:1},{w:[2,1,4,6],f:0},{w:[3,2,5,4,2],f:1}];
function product(a,b){const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
let checks=0,polys=0;
for(const {w,f} of configs){
 const q=w.length,inv=x=>x<f?x:f+((x-f)^1);
 const W=BigInt(w.reduce((a,b)=>a+b,0)),Z=W*W,F=BigInt(w.slice(0,f).reduce((a,b)=>a+b,0));
 const A=BigInt(w.reduce((s,x)=>s+x*x,0)),B=BigInt(w.reduce((s,x,i)=>s+x*w[inv(i)],0));
 for(let n=3;n<=5;n++){
  const E=[],idx=Array.from({length:n},()=>[]);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=E.push([i,j])-1;
  if(q**E.length>100000)continue;
  for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
   const d=v-u-1,perm=Array.from({length:n},(_,j)=>j===u?v:j===v?u:j);
   const image=E.map(([a,b])=>idx[perm[a]][perm[b]]),tw=E.map(([a,b])=>perm[a]>perm[b]);
   const hist=Array(E.length+1).fill(0n);
   for(let a=0;a<q**E.length;a++){
    let s=a,x=[],mass=1n;for(let k=0;k<E.length;k++){x.push(s%q);mass*=BigInt(w[s%q]);s=Math.floor(s/q);}
    const k=E.reduce((z,_,i)=>z+Number((tw[i]?inv(x[i]):x[i])!==x[image[i]]),0);
    hist[k]+=mass;checks++;
   }
   let pred=[F,W-F];
   for(let i=0;i<n-2;i++){const z=i<d?B:A;pred=product(pred,[z,0n,Z-z]);}
   pred=pred.map(k=>k*W**BigInt(E.length-(2*n-3)));
   if(hist.some((z,i)=>z!==(pred[i]||0n)))throw Error('biased swap');
   polys++;
  }
 }
}
console.log({checks,polys});
```
