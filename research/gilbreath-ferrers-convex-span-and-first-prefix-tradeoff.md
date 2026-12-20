# One Ferrers bank minimizes every convex span cost, but not every purchase prefix

Within [Shannon's fixed lifetime schedule and chosen neutral endpoints](https://github.com/eliottcassidy2000/math/blob/252b28ce157e115c195196e14d8f21d4d309c826/research/shannon-gilbreath-nested-interval-bank-ferrers-count-shortest-pairing.md), [Euler's eight joint optima](https://github.com/eliottcassidy2000/math/blob/2f28a1731a4be51c8cd4260ace29dd7ce7c93b3e/research/euler-nested-interval-eight-optima-petersen-clock.md) have the same total and maximum interval lengths. One of the eight is more balanced in a stronger exact sense: **for every k, it minimizes the sum of the k longest intervals among all 13,547,520 eligible pairings**. But no final shortest bank minimizes the amount of interval span bought by row 116.

## Every convex full-bank objective

In the two flexible blocks, sort both lists by physical position and match in order. Keep the other six pairs and three neutral intervals as in Euler's description. The decreasing length vector is
```
74972,45614,44643,35563,20856,15161,9620,9599,8903,2190,4,1,1,1
```
To prove the global assertion (not just among the eight tie banks), for each threshold t evaluate the minimum of the stop-loss cost `sum max(length − t,0)` by the standard lifetime-compatible assignment DP. It suffices to test the 115 distinct candidate length/zero breakpoints. Between adjacent breakpoints all assignment cost curves are affine, so endpoint domination of a specific bank against each competitor implies domination throughout the interval. In the replay this bank attains the minimum at all 115 breakpoints. Equivalently, for every k use
```
sum of k longest lengths = min_t [k*t + sum max(length − t,0)].
```
The resulting sharp cumulative vector is (74972,120586,165229,200792,221648,236809,246429,256028,264931,267121,267125,267126,267127,267128). Therefore the displayed bank minimizes every nondecreasing convex function of length summed over the 14 intervals. It is the unique optimizer for any strictly convex nondecreasing function: any such minimizer must have the same sorted vector by strictness of the discrete convex increments and hence the same total. Within the eight equal-total banks, sorted matching in the two disjoint blocks uniquely minimizes squared lengths by the strict exchange inequality. The squared-length sum including the neutral intervals is 11,892,735,584.

## Buying before final completion has a genuine tradeoff

When the target is row 116, only the intervals anchored at negative cuts 224659 and 149679 have been bought in this schedule. The first is forced and has length 74,972. The second can be a neutral unit interval or be paired to an eligible positive. For each choice, hold that partner fixed and minimize the eventual total by the same assignment DP. The full nondominated frontier (length paid by row 116, eventual total length) is
```
(74,973, 401,243): anchor 149679 to its neutral unit neighbor
(82,967, 283,118): pair 149679 with 157674
(120,586, 267,128): pair 149679 with 104065
```
In particular, buying the cheapest possible prefix makes final length **134,115 larger**, even though every one of these schedules attains the same sharp bit count at every deadline. All eight final shortest banks pay 120,586 at row 116. The convex conclusion for the full bank cannot be used to infer optimal geometry at its purchase prefixes. This is a tradeoff within the fixed lifetime normalization, not a minimum over all possible nested cut sets or real next-prime prefix observers.

## Exact replay

```js
const [P,N] = [[[149687,118],[104065,110],[157674,97],[225278,89],[104077,86],[235563,85],[161445,84],[126171,83],[163628,81],[225970,81],[225965,81]],[[224659,128],[149679,116],[202317,114],[31554,97],[104073,96],[235564,96],[141332,94],[189715,92],[100985,90],[256419,90],[99445,88],[152542,88],[161438,88],[235590,84]]];
const major = (P,N)=>{
const n=N.length,m=P.length, Z=1<<n, X=[];for(let i=0;i<m;i++)for(let j=0;j<n;j++)if(N[j][1]>=P[i][1]) X.push(Math.abs(N[j][0]-P[i][0]));
const th=[...new Set([0,1,...X])].sort((a,b)=>a-b);
const allowed=P.map(([p,l])=>N.map(([q,k],j)=>k>=l?[j,Math.abs(q-p)]:null).filter(Boolean));
function opt(g){let d=new Float64Array(Z).fill(Infinity),pa=[];d[0]=0;
 for(let i=0;i<m;i++){let e=new Float64Array(Z).fill(Infinity),row=new Int32Array(Z).fill(-1);
  for(let mask=0;mask<Z;mask++)if(Number.isFinite(d[mask]))for(const [j,z] of allowed[i])if(!(mask>>j&1)){
   const q=mask|1<<j,y=d[mask]+g(z,i,j);if(y<e[q]){e[q]=y;row[q]=j;}
  }d=e;pa.push(row);
 }
 let x=0,ans=Infinity;for(let i=0;i<Z;i++)if(d[i]<ans){ans=d[i];x=i;}
 const ar=[];for(let i=m-1;i>=0;i--){let j=pa[i][x];ar[i]=j;x^=1<<j;}
 return [ans,ar];
}
const quad=opt(x=>x*x),arr=quad[1].map((j,i)=>Math.abs(P[i][0]-N[j][0])).concat(1,1,1).sort((a,b)=>b-a),sum=[];let z=0;for(const x of arr)sum.push(z+=x);
let lower=Array(14).fill(Infinity),counter=[];
for(const t of th){const [c,a]=opt(z=>Math.max(z-t,0));const v=c+3*Math.max(1-t,0); for(let k=1;k<=14;k++)if(k*t+v<lower[k-1])lower[k-1]=k*t+v;if(v<arr.reduce((u,w)=>u+Math.max(w-t,0),0))counter.push([t,v,a]);}
return {quad,arr,sum,lower,counter:counter.slice(0,5),n:th.length};
};
const early = (P,N)=>{
 const m=P.length,n=N.length,Z=1<<n;
 const g=(v)=>{let dp=new Float64Array(Z).fill(Infinity);dp[0]=0;let prev=[];
 for(let i=0;i<m;i++){
 let a=new Float64Array(Z).fill(Infinity),q=new Int32Array(Z).fill(-1);
 for(let mask=0;mask<Z;mask++)if(Number.isFinite(dp[mask]))for(let j=0;j<n;j++)if(!(mask>>j&1)&&N[j][1]>=P[i][1]&&((j===1)===(i===v))){
 let nm=mask|1<<j,w=dp[mask]+Math.abs(P[i][0]-N[j][0]);if(w<a[nm]){a[nm]=w;q[nm]=j;}
 }dp=a;prev.push(q);
 }
 let ans=Infinity,mask=0;for(let m=0;m<Z;m++)if(dp[m]<ans){ans=dp[m];mask=m;}
 if(!Number.isFinite(ans))return null;const look=[];for(let i=P.length-1;i>=0;i--){look[i]=prev[i][mask];mask^=1<<look[i];}
 return [74972+(v<0?1:Math.abs(P[v][0]-N[1][0])),ans+3,v,look];};
 const a=Array.from({length:m+1},(_,i)=>g(i-1)).filter(Boolean).sort((a,b)=>a[0]-b[0]);return a.filter(x=>!a.some(y=>y[0]<=x[0]&&y[1]<=x[1]&&(y[0]<x[0]||y[1]<x[1])));
};
const a=major(P,N), b=early(P,N);
if(a.n!==115 || a.counter.length || a.quad[0]+3!==11892735584 || String(a.sum)!==String(a.lower))throw Error('convex bounds');
if(JSON.stringify(b.map(x=>x.slice(0,3)))!=='[[74973,401243,-1],[82967,283118,2],[120586,267128,1]]')throw Error('prefix frontier');
```

Archive draws: [dyadic Ferrers carries](https://github.com/eliottcassidy2000/math/blob/685248912ff172413bf5e33a3846e51b36e5fa8b/research/hadamard-ferrers-dyadic-sandwich-carry-staircase.md) keep each expansion level named, [powered divisor boards](https://github.com/eliottcassidy2000/math/blob/685248912ff172413bf5e33a3846e51b36e5fa8b/research/littlewood-zeckendorf-divisor-board-and-sandwich-rank.md) use nested Ferrers boundaries without forgetting which row is read, and [the multiarm Jordan profile](https://github.com/eliottcassidy2000/math/blob/b12a84fc2d29d06a776cfda8f922e79f9e2f1f64/research/toda-multiarm-coxeter-jordan-profile-at-every-eigenvalue.md) supplies a separate example of a full size vector containing more information than either its sum or its maximum.
