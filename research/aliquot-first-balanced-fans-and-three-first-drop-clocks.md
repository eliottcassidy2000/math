# Real aliquot joins, distinct first-drop clocks

Let s(n)=σ(n)−n. A rising parent of y is n<y with s(n)=y, and a falling parent has n>y. A first-drop clock measures the first iterate strictly below its own starting seed; the receipt's join coordinate is separate. This is an actual-integer analogue for the [two-mark Collatz receipts](https://github.com/eliottcassidy2000/math/blob/f671ad9c63b6ff282cf53762a8ed17bcca8d123e/research/collatz-sharp-paired-square-join-horizon-32.md), not a modular shadow or an orbit-descent proof.

| Minimum number on both sides | Least y | Rising parents | Falling parents |
|---|---:|---:|---:|
|1|16|1|1|
|2|106|2|2|
|3|2,440|3|3|
|4|611,444|4|5|
|5|6,633,804|7|5|

At 2,440 the parents are 1,880, 1,900, 2,180 from below and 3,146, 3,244, 4,874 from above. The below group first drops at step 15 to 1,606; the above group drops at step 1. At 611,444 the clocks are 2 and 1 respectively (the next value is 493,324).

The fifth rung has **three clocks at one join, two even within the rising side**. Parents 4,165,236; 4,510,644; 4,847,316; 4,877,556; 4,923,924; and 4,975,332 first drop together to 3,287,296 at step 24. The seventh rising parent, 6,515,776, first drops at step 4 to 6,454,460. The falling parents 7,877,476; 8,546,788; 8,709,076; 8,751,412; and 8,808,868 first drop at step 1. All twelve meet after exactly one step, at 6,633,804. The common continuation is:
```
6633804 9573044 8570284 6454460 7182436 5467992 8393688 14339412
22351788 36599412 48799244 43168660 47485568 54395092 45227564
33920680 42400940 48152740 54014612 40510966 23830034 13149166
6574586 3287296
```

## Complete finite certificate

Sieve proper-divisor sums through twice the target bound N. This gets every rising parent. Odd targets through 6,633,804 never have three rising parents (and the ones below 106 have fewer than two, with none below 16 having one). For even y, an even falling parent has n/2 and 1 as proper divisors, so n≤2(y−1). An odd falling parent must be an odd square: σ(n) must be odd and each odd-prime geometric factor is odd exactly when its exponent is even. For n=r², s(n)≥r+1, so enumerate every odd r<N, regardless of how large n is. In particular the first target with three rising parents and any falling parent is 1,374, and its odd-square parent is 1,885,129=1,373². It is missed by cutting off the search at twice that target. The earlier [small prime-power rise result](https://github.com/eliottcassidy2000/math/blob/915db63bf41d9e31b03bafbdd0ab44af83b15347/research/aliquot-prime-power-rise-parent-classification-square-target-obstruction.md) is a distinct restriction. [Pollack–Pomerance–Thompson](https://arxiv.org/abs/1706.03120) provide unbounded same-side fans; the finite balanced minimum here does not establish infinite balanced fans.

Replay in JavaScript (all sums are exact here, since σ(m)≤m(1+log m); this is below 2⁵³ up to N² and below 2³¹ through 2N):
```js
function census(N){
 const s=new Int32Array(2*N+1);
 for(let d=1;d<=N;d++) for(let m=d+d;m<=2*N;m+=d) s[m]+=d;
 const a=new Uint16Array(N+1), b=new Uint16Array(N+1);
 for(let n=1;n<=N;n++){const y=s[n];if(n<y&&y<=N)a[y]++;}
 for(let n=2;n<2*N;n+=2){const y=s[n];if(y<n&&y<=N&&!(y&1))b[y]++;}
 const f=new Int32Array(N+1);
 for(let p=3;p*p<=N;p+=2)if(!f[p])for(let m=p*p;m<=N;m+=2*p)if(!f[m])f[m]=p;
 const sq=[];
 for(let r=3;r<N;r+=2){let n=r*r,v=r,S=1;while(v>1){let p=f[v]||v,g=1,z=1;while(v%p===0){v/=p;z*=p;g+=z;z*=p;g+=z;}S*=g;}
 const y=S-n;if(y<n&&y<=N){b[y]++;if(a[y]>=1)sq.push([y,n]);}}
 const best=[],odd=[];
 for(let y=1;y<=N;y++){if(y&1){if(a[y]>=3)odd.push([y,a[y]]);continue;}for(let k=1;k<=Math.min(a[y],b[y]);k++)if(!best[k])best[k]=[y,a[y],b[y]];}
 function parents(y){let rise=[],fall=[];for(let n=1;n<2*y;n++){if(s[n]!==y)continue;if(n<y)rise.push(n);if(n>y&&!(n&1))fall.push(n);}for(const [t,n] of sq)if(t===y)fall.push(n);return {y,rise,fall};}
 return {best,odd:odd.slice(0,10),oddCount:odd.length,parents:best.filter(Boolean).map(x=>parents(x[0])),regression:parents(1374)};}
const report=census(6633804);
console.log(report);
function proper(n) {
 if(n<=1)return 0;
 let y=1;
 for(let j=2;j*j<=n;j++) if(n%j===0)y+=j+(j*j===n?0:n/j);
 return y;
}
for(const {y,rise,fall} of report.parents){
 for(const n of [...rise,...fall]){
  let x=n,d=0;
  do { x=proper(x); d++; } while(x>=n&&d<100);
  console.log({y,n,firstDrop:d,landing:x});
 }
}
```
