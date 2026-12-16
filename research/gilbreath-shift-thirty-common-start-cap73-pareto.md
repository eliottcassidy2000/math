# One shift-30 CRT start cannot optimize both horizons

The [separate physical cap-73 frontiers](https://github.com/eliottcassidy2000/math/blob/c4b8e8c9540df820fd4131af70cb9c0b310d7212/research/weil-gilbreath-shift-thirty-physical-wheel-frontier-through-73.md) leave 45 sites with eleven endpoints, 51 with twelve. Here keep **one common start class** while protecting all twelve endpoints. Measure x on the old eleven-endpoint interior and y on the full twelve-endpoint interior. Then the exact (coordinatewise minimal) frontier is

| x old | y full | Physical start classes on that point |
|---:|---:|---:|
| 45 | 54 | 1 |
| 46 | 53 | 26 |
| 47 | 51 | 8 |

The original 36 eleven-horizon optima include 32 that already protect the twelfth endpoint; exactly four are rejected, all by prime 43, where their selected half-offset residue is 365 mod 43. The obstruction to simultaneous optimization is therefore not simply that the 45-site starts all kill the new endpoint. Even the legal ones put too much of their unresolved set in the 29-slot suffix: the unique best keeps nine, whereas an optimum of type (47,51) keeps four.

This is different from [Littlewood's late-winner prefix census](https://github.com/eliottcassidy2000/math/blob/0c08a96f94767bf36fd675b335ba8bad7c54187f/research/littlewood-gilbreath-shift-thirty-exact-wheel-lower-tail.md): we do not change wheel depth. Nor is it a result about simultaneous primality. It gives three literal policies for a search expected to switch between an eleven- and twelve-endpoint target.

## Exact exhaustion

Every 12-protecting class is a legal 11-protecting class on the old interval. So x≥45; y≥51 by the cited separate exact census. For y=51, inspect all 78 optimal physical start classes; their x histogram is 47:8, 48:45, 49:22, 50:3. Classifying every 12-protecting class with x≤46 gives (45,54) and (46,53) as the minima at their x. A class with x≥47 and y≥51 is dominated by (47,51), so there are no other frontier points.

The constrained replay uses the cited max-coverage recursion, retaining all classes below a fixed cutoff 46 rather than only the minimizer. At each node, the sum of the largest still-coverable old intersections for every unused prime overestimates achievable coverage because it ignores overlaps. The branch is ignored only when even that optimistic remaining count exceeds 46. The replay visits 27,741 nodes and collects 2,141 physical classes with x≤46. The y=51 histogram is also reproducible from the unmodified cited routine, not just the example below.

```js
const solve=()=>{function compute(L,Q,seed){const E=Array.from({length:L},(_,j)=>[0,0,2,9,17,17,35][Math.min(j,6)]+30*j), I=Array.from({length:335-1},(_,i)=>i+1).filter(i=>!E.includes(i)),N=Math.ceil(I.length/32),O=Q.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(e=>e%p!==r)).map(r=>{const m=new Uint32Array(N);I.forEach((h,j)=>{if(h%p===r)m[j>>>5]|=1<<(j&31)});return{r,m};})),A=O.map(()=>new Uint32Array(N)),B=O.map(a=>new Uint8Array(a.length)),root=new Uint32Array(N);
I.forEach((h,j)=>root[j>>>5]|=1<<(j&31));function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0xf0f0f0f,0x1010101)>>>24;}function ol(x,y){let t=0;for(let j=0;j<N;j++)t+=pop(x[j]&y[j]);return t;}
let x=root.slice();for(let i=0;i<O.length;i++){const y=O[i].find(y=>y.r===seed[i])??O[i].slice().sort((a,b)=>ol(b.m,x)-ol(a.m,x))[0];for(let j=0;j<N;j++)x[j]&=~y.m[j];}let opts=[];let best=46,count=0,nodes=0,example=[]; const r=[];
function go(i,M,rem){nodes++;if(i===O.length){if(rem<=best){count++;example=r.slice();opts.push([rem,example]);}return;}
let z=0;for(let k=i;k<O.length;k++){let max=0;for(let j=0;j<O[k].length;j++){const h=ol(M,O[k][j].m);if(h>max)max=h;if(k===i)B[i][j]=h;}z+=max;}if(rem-z>best)return;
const V=A[i];for(let k=0;k<O[i].length;k++){if(rem-z+(Math.max(...B[i])-B[i][k])>best)continue;const {r:a,m}=O[i][k];for(let j=0;j<N;j++)V[j]=M[j]&~m[j];r[i]=a;go(i+1,V,rem-B[i][k]);}}
go(0,root,I.length);return{L,p:Q.at(-1),best,count,nodes,example,opts};}
return compute(12,[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73],[]);};
const x=solve();
const Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
const E=[0,30,62,99,137,167,215,245,275,305,335,365];
const I=Array.from({length:364},(_,i)=>i+1).filter(x=>!E.includes(x));
const left=(S,X)=>X.filter(v=>S.every((r,j)=>v%Q[j]!==r)).length;
const out={};
for(const [a,S] of x.opts){
 const b=left(S,I);
 if(b<(out[a]?.[0]??Infinity))out[a]=[b,1];
 else if(b===out[a][0])out[a][1]++;
}
if(x.count!==2141 || JSON.stringify(out)!=='{"45":[54,1],"46":[53,26]}')throw Error(JSON.stringify(out));
const S=[1,1,3,4,12,4,18,14,9,23,33,27,7,8,29,20,43,2,39,44];
if(Q.some((p,j)=>E.some(e=>e%p===S[j])) ||
   left(S,I)!==51 || left(S,I.filter(n=>n<335))!==47)throw Error("joint witness");
```

The reusable operation is to hold the protected endpoints fixed while varying the observed window. Optimizing two windows independently can buy each improvement with a different CRT address. Keeping a common address exposes the trade rather than hiding it.
