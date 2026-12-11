# The full transport metric and an optimal-order finite observer for the scalar-twist staircase

This extends [Weil's adjacent convex-order law](https://github.com/eliottcassidy2000/math/commit/746215c2838c4a7dea3178851ce0d66c8f22a67d). We work with the **size-biased** fiber-size law U_t, where one samples a uniform input pair and observes its output fiber size divided by the known principal phase size. The result is for the chart law at any odd p, including the stated elliptic chart at p=7, not arbitrary orbit histograms.

## All-pairs Wasserstein distance

For 0≤t<u≤B put b=B−t, d=u−t, m=floor(b/2), and a=1−1/p. Then
`
W1(U_t,U_u)=2 p^(−B) [ a min(d,m) + (1−2/p) 1_{b odd and d>m} ].
`
For fixed starting stage this saturates after ceil(b/2) steps. Adding adjacent costs generally overestimates the direct transport; for instance if B is even the total path length from 0 to B is 2p^(−B)[a(B−1)+1−2/p], but the endpoint distance is a B p^(−B).

**Proof.** Cancel the common linear prefix; the remaining mass p^(−t) compares Q_b with d new linear atoms plus p^(−d)Q_(b−d). For computing signed CDF differences multiply the coordinate by p^b. The old law has a zero-square atom at p^m with weight p^(−ceil(b/2)), and doubled atoms 2p^j with weights a p^(−j) for 0≤j<ceil(b/2). The new low linear atoms p^j, 0≤j<d, have those same weights; doubled atoms with indices d and up coincide wherever the two ranges overlap. The new zero-square atom is strictly higher than p^m unless b is even and d=1; in the latter case it stays at p^m with reduced weight. Both laws have equal mean.

Below p^m, the positive part of CDF_new−CDF_old consists exactly of the disjoint intervals (p^j,2p^j) of height a p^(−j), for 0≤j<min(d,m). If b is even the old CDF reaches 1 at p^m, so there are no more positive intervals. If b is odd the old law has one more atom at 2p^m. On (p^m,2p^m) the difference is positive only when d>m, then it is (1−2/p)p^(−m), since the old zero-square mass and the new linear mass are both at p^m. Past 2p^m the old CDF is again 1. Double this positive area because the total signed area is zero by equal means, and restore the factor p^(−t−b).

## A rare-event observer recognizes the stage

Nonzero-square atoms are exactly recognizable as 2p^(j−B) since p is odd, whereas the other atoms are pure powers of p. With n independent observations, return the smallest j of any observed doubled atom, or B if none appeared. This never underestimates t. At t<B it makes an error exactly when the marker 2p^(t−B) is absent. The marker has probability a p^(−t), so the exact error is (1−a p^(−t))^n. At t=B no error is possible.

Set λ=1−(p−1)p^(−B) for B≥1. The worst-case optimal error after n observations lies between λ^n/2 and λ^n. For the lower bound, stages B−1 and B coincide through their linear prefix and have extra overlap p^(−B) at p^(−1). Their common subprobability measure thus has mass λ; its n-fold product is a shared submeasure for the two experiments and contributes at least λ^n/2 minimax error. For the upper bound use the observer above. No mean or moment estimate is required; the first doubled atom does the work. This is a finite-sample statement with exact observed integer fiber sizes, not an algorithm to compute fiber sizes from raw orbit points or with missing marks.

## Replay

Checks all pair distances and the marker and terminal common mass in 4,896 instances.
```js
function laws(p,B,t){
 const f=new Map(),a=(u,w)=>{f.set(u,(f.get(u)||0n)+w)};
 for(let h=0;h<t;h++)a(p**BigInt(h),(p-1n)*p**BigInt(B-h-1));
 const b=B-t,L=Math.ceil(b/2);
 a(p**BigInt(B-L),p**BigInt(b-L));
 for(let j=0;j<L;j++)a(2n*p**BigInt(t+j),(p-1n)*p**BigInt(b-j-1));
 return f;
}
function replay(){
 let checks=0;
 for(const p of [3n,5n,7n,11n,13n,17n])for(let B=1;B<=16;B++)for(let t=0;t<B;t++)for(let u=t+1;u<=B;u++){
  const f=laws(p,B,t),g=laws(p,B,u),knots=[...new Set([...f.keys(),...g.keys()])].sort((a,b)=>a<b?-1:1);
  let w=0n,F=0n;
  for(let j=0;j<knots.length-1;j++){let x=knots[j];F+=(g.get(x)||0n)-(f.get(x)||0n);w+=(F<0n?-F:F)*(knots[j+1]-x);}
  const b=B-t,d=u-t,m=Math.floor(b/2),l=BigInt(Math.min(d,m)),e=BigInt((b%2===1&&d>m)?1:0);
  const expected=2n*p**BigInt(B-1)*((p-1n)*l+(p-2n)*e);
  if(w!==expected)throw Error("W1");
  const marker=2n*p**BigInt(t);
  if(g.has(marker)||f.get(marker)!==(p-1n)*p**BigInt(B-t-1))throw Error("marker");
  if(t===B-1){
   let common=0n;for(const [x,a] of f){const b=g.get(x)||0n;common+=a<b?a:b;}
   if(common!==p**BigInt(B)-(p-1n))throw Error("common mass");
  }
  checks++;
 }
 return checks;
}
console.log(replay());
```
