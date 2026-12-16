# The ten targeted extras cost only one site with either shift-30 horizon at cap 73

The [ten-target minimum prime bank](https://github.com/eliottcassidy2000/math/blob/ffdc7594b688ac633a3beb0f12430f7463e30a4c/research/gilbreath-shift-thirty-near-miss-targeted-cover-frontier.md) and [pinned six-site price](https://github.com/eliottcassidy2000/math/blob/36e8d984a4329a1b82f586cd97c8f98a8e6d890e/research/gilbreath-shift-thirty-targeted-wheel-global-coverage-price.md) are different optimizations. [Shannon relaxed the pins](https://github.com/eliottcassidy2000/math/blob/151dee8863e2b054945e6f408c69b0b27ce2db02/research/gilbreath-shift-thirty-flexible-target-cover-exact-premium.md) on the eleven-endpoint search. Here at cap 73 the sharp flexible premiums are **one site for both eleven and twelve protected endpoints**, attained by changing **one residue** of an unrestricted optimum each time.

| Protected endpoints | Unrestricted minimum | All ten covered, same cap | One change attaining it |
|---:|---:|---:|---|
| 11 | 45 | 46 | mod 41: excluded half-offset 11 → 27, newly covering 191 |
| 12 | 51 | 52 | mod 31: excluded half-offset 4 → 1, newly covering 32 |

For the lower bound, filter [the complete optimizer census](https://github.com/eliottcassidy2000/math/blob/c4b8e8c9540df820fd4131af70cb9c0b310d7212/research/weil-gilbreath-shift-thirty-physical-wheel-frontier-through-73.md): each of its 36 eleven-endpoint classes and 78 twelve-endpoint classes leaves some target unresolved. The smallest target remainder is one, attained by five and twenty classes, respectively. The one-change witnesses below give the upper bounds. The digit vectors list the excluded half-offset residue at each successive odd prime through 73 (not the actual CRT start residue, which is −2 times the listed digit at that prime). Changing one such digit does not preserve the primality of any previous start.

The result extends the search controls without overfitting to the original repair. On both horizons an almost-optimal full-window progression can absorb every previously troublesome target. This does not guarantee a candidate with prime endpoints, let alone a consecutive packet.

```js
function compute(L,Q,seed){const E=Array.from({length:L},(_,j)=>[0,0,2,9,17,17,35][Math.min(j,6)]+30*j), I=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(i=>!E.includes(i)),N=Math.ceil(I.length/32),O=Q.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(e=>e%p!==r)).map(r=>{const m=new Uint32Array(N);I.forEach((h,j)=>{if(h%p===r)m[j>>>5]|=1<<(j&31)});return{r,m};})),A=O.map(()=>new Uint32Array(N)),B=O.map(a=>new Uint8Array(a.length)),root=new Uint32Array(N);
I.forEach((h,j)=>root[j>>>5]|=1<<(j&31));function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0xf0f0f0f,0x1010101)>>>24;}function ol(x,y){let t=0;for(let j=0;j<N;j++)t+=pop(x[j]&y[j]);return t;}
let x=root.slice();for(let i=0;i<O.length;i++){const y=O[i].find(y=>y.r===seed[i])??O[i].slice().sort((a,b)=>ol(b.m,x)-ol(a.m,x))[0];for(let j=0;j<N;j++)x[j]&=~y.m[j];}let opts=[];let best=x.reduce((s,t)=>s+pop(t),0),count=0,nodes=0,example=[]; const r=[];
function go(i,M,rem){nodes++;if(i===O.length){if(rem<best){best=rem;count=0;opts=[];}if(rem===best){count++;example=r.slice();opts.push(example);}return;}
let z=0;for(let k=i;k<O.length;k++){let max=0;for(let j=0;j<O[k].length;j++){const h=ol(M,O[k][j].m);if(h>max)max=h;if(k===i)B[i][j]=h;}z+=max;}if(rem-z>best)return;
const V=A[i];for(let k=0;k<O[i].length;k++){if(rem-z+(Math.max(...B[i])-B[i][k])>best)continue;const {r:a,m}=O[i][k];for(let j=0;j<N;j++)V[j]=M[j]&~m[j];r[i]=a;go(i+1,V,rem-B[i][k]);}}
go(0,root,I.length);return{L,p:Q.at(-1),best,count,nodes,example,opts};}

const Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
const T=[32,95,161,191,236,242,285,294,312,324];
const Z=[[11,46,{"prev":[1,3,3,1,5,9,14,5,6,2,1,11,21,37,19,58,41,36,69,32],"next":[1,3,3,1,5,9,14,5,6,2,1,27,21,37,19,58,41,36,69,32],"p":41,"r0":11,"r1":27,"oldMiss":[191]}],[12,52,{"prev":[1,1,3,4,12,4,18,14,9,4,5,13,7,8,29,20,43,2,27,44],"next":[1,1,3,4,12,4,18,14,9,1,5,13,7,8,29,20,43,2,27,44],"p":31,"r0":4,"r1":1,"oldMiss":[32]}]];
function live(x,S){return S.every((r,j)=>x%Q[j]!==r);}
for(const [L,w,b] of Z){
 const E=Array.from({length:L},(_,i)=>[0,0,2,9,17,17,35][Math.min(i,6)]+30*i);
 const X=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(x=>!E.includes(x));
 const u=compute(L,Q,b.prev);
 if(u.best!==w-1||u.count!==(L===11?36:78))throw Error("source optimum census");
 const F=u.opts.map(S=>T.filter(x=>live(x,S)).length);
 if(Math.min(...F)!==1||F.filter(x=>x===1).length!==(L===11?5:20))throw Error("target lower bound");
 if(b.next.some((r,j)=>E.some(x=>x%Q[j]===r))||
    T.some(x=>live(x,b.next))||X.filter(x=>live(x,b.next)).length!==w||
    b.prev.filter((r,j)=>r!==b.next[j]).length!==1)throw Error("single edit witness");
}
```

## Complete flexible frontier at four caps

A separate suffix-DP enumeration allows all compatible repairs, not just the one-residue witnesses. Counts of physically different optimal CRT classes are in parentheses.

| Cap | Eleven protected | Twelve protected |
|---:|---:|---:|
| 41 | 76 (3) | 84 (15) |
| 59 | 59 (5) | 65 (4) |
| 67 | 52 (2) | 58 (9) |
| 73 | 46 (15) | 52 (36) |

The ten-bit suffix DP is exact: its state is the subset of named targets still uncovered. A branch dies only if no compatible selection on the remaining primes can cover that subset, or the independent per-prime coverage bound cannot tie the incumbent. Unlike capping one repair, no named target is bound to a specific prime.

```js
const table = (()=>{function compute(L,Q,seed,F){const E=Array.from({length:L},(_,j)=>[0,0,2,9,17,17,35][Math.min(j,6)]+30*j), I=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(i=>!E.includes(i)),N=Math.ceil(I.length/32),O=Q.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(e=>e%p!==r)).map(r=>{const m=new Uint32Array(N);I.forEach((h,j)=>{if(h%p===r)m[j>>>5]|=1<<(j&31)});return{r,m};})),A=O.map(()=>new Uint32Array(N)),B=O.map(a=>new Uint8Array(a.length)),root=new Uint32Array(N);
I.forEach((h,j)=>root[j>>>5]|=1<<(j&31));function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0xf0f0f0f,0x1010101)>>>24;}function ol(x,y){let t=0;for(let j=0;j<N;j++)t+=pop(x[j]&y[j]);return t;}
let x=root.slice();for(let i=0;i<O.length;i++){const y=O[i].find(y=>y.r===seed[i])??O[i].slice().sort((a,b)=>ol(b.m,x)-ol(a.m,x))[0];for(let j=0;j<N;j++)x[j]&=~y.m[j];}const ix=F.map(f=>I.indexOf(f)),T=O.map(A=>A.map(o=>ix.reduce((r,j,k)=>r|((o.m[j>>>5]>>>(j&31)&1)<<k),0))),can=Array.from({length:O.length+1},()=>new Uint8Array(1<<F.length));
can[O.length][0]=1;
for(let i=O.length-1;i>=0;i--)for(let need=0;need<can[i].length;need++)can[i][need]=T[i].some(mask=>can[i+1][need&~mask]);
let m=(1<<F.length)-1; x=root.slice();
for(let i=0;i<O.length;i++){const s=O[i].map((o,k)=>[o,k]).filter(([o,k])=>can[i+1][m&~T[i][k]]).sort(([a],[b])=>ol(b.m,x)-ol(a.m,x));const pair=s.find(([y])=>y.r===seed[i])??s[0]; const [y,k]=pair; m&=~T[i][k];for(let j=0;j<N;j++)x[j]&=~y.m[j];}
let opts=[];let best=x.reduce((s,t)=>s+pop(t),0),count=0,nodes=0,example=[]; const r=[];
function go(i,M,rem){nodes++;let need=0;for(let u=0;u<ix.length;u++)need|=((M[ix[u]>>>5]>>>(ix[u]&31)&1)<<u);if(!can[i][need])return;if(i===O.length){if(rem<best){best=rem;count=0;opts=[];}if(rem===best){count++;example=r.slice();opts.push(example);}return;}
let z=0;for(let k=i;k<O.length;k++){let max=0;for(let j=0;j<O[k].length;j++){const h=ol(M,O[k][j].m);if(h>max)max=h;if(k===i)B[i][j]=h;}z+=max;}if(rem-z>best)return;
const V=A[i];for(let k=0;k<O[i].length;k++){if(!can[i+1][need&~T[i][k]]||rem-z+(Math.max(...B[i])-B[i][k])>best)continue;const {r:a,m}=O[i][k];for(let j=0;j<N;j++)V[j]=M[j]&~m[j];r[i]=a;go(i+1,V,rem-B[i][k]);}}
go(0,root,I.length);return{L,p:Q.at(-1),best,count,nodes,example,opts};}

const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73],F=[32,95,161,191,236,242,285,294,312,324],res=[];
for(const L of [11,12]){let S=[];for(const p of [41,59,67,73]){const r=compute(L,P.filter(q=>q<=p),S,F);res.push(r);S=r.example;}}return res;})();
const expected=[[11,41,76,3],[11,59,59,5],[11,67,52,2],[11,73,46,15],[12,41,84,15],[12,59,65,4],[12,67,58,9],[12,73,52,36]];
if(JSON.stringify(table.map(x=>[x.L,x.p,x.best,x.count]))!==JSON.stringify(expected))throw Error("full target census");
```
