# The five-prime targeted repair costs global wheel coverage

After the [eleven-endpoint near miss](https://github.com/eliottcassidy2000/math/blob/49faf486ed82a2b5ab09d9b60041687efc5b3f92/research/gilbreath-shift-thirty-partial-wheel-first-eleven-screen.md), the [five-prime targeted bank](https://github.com/eliottcassidy2000/math/blob/ffdc7594b688ac633a3beb0f12430f7463e30a4c/research/gilbreath-shift-thirty-near-miss-targeted-cover-frontier.md) pins half-offset residues (p,r)=(5,1),(11,10),(17,5),(31,2),(41,37). How much does pinning this particular realization cost the rest of the window? Exact exhaustive optimization gives:

| Wheel cap | Unrestricted minimum unresolved | Minimum with the five residues pinned | Number of pinned optimum classes |
|---:|---:|---:|---:|
| 41 | 72 | 78 | 25 |
| 59 | 57 | 63 | 3 |
| 67 | 51 | 57 | 17 |
| 73 | 45 | 51 | 6 |

In this comparison the displayed repair costs exactly **six extra unresolved sites** at every checked cap. The targets are forced composite by the choice of residue, but this does not improve the complete partial-cover objective. It need not apply to a different targeted bank or to an optimal wheel constrained simply to cover the ten sites by any means.

The cap-73 eleven-endpoint scan also finished: **12,160,000,000** starts over 38,000 beam classes, **11,656,686** passed the endpoint sieve and **none** passed all eleven probable-primality tests. The cap-59 targeted screen has seen another eleven-endpoint near miss at 142527596641716489567115963 with **13 fresh extra offsets**, disjoint from the ten pinned targets: 16,40,84,120,150,280,288,304,336,466,544,564,600. This establishes only a failure of that candidate; the targeted screen was still running.

The replay takes the [exact full-window optimizer](https://github.com/eliottcassidy2000/math/blob/c4b8e8c9540df820fd4131af70cb9c0b310d7212/research/weil-gilbreath-shift-thirty-physical-wheel-frontier-through-73.md) and filters legal residues at the named primes *before* any branch, keeping the complete set of physical histories. Exact uncovered counts are computed in integers, not by truncating a floating objective (the separate MILP returned 50.999… at cap 73).

```js
function replay(){

function compute(L,Q,seed,F){const E=Array.from({length:L},(_,j)=>[0,0,2,9,17,17,35][Math.min(j,6)]+30*j), I=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(i=>!E.includes(i)),N=Math.ceil(I.length/32),O=Q.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(e=>e%p!==r)&&(F[p]===undefined||F[p]===r)).map(r=>{const m=new Uint32Array(N);I.forEach((h,j)=>{if(h%p===r)m[j>>>5]|=1<<(j&31)});return{r,m};})),A=O.map(()=>new Uint32Array(N)),B=O.map(a=>new Uint8Array(a.length)),root=new Uint32Array(N);
I.forEach((h,j)=>root[j>>>5]|=1<<(j&31));function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0xf0f0f0f,0x1010101)>>>24;}function ol(x,y){let t=0;for(let j=0;j<N;j++)t+=pop(x[j]&y[j]);return t;}
let x=root.slice();for(let i=0;i<O.length;i++){const y=O[i].find(y=>y.r===seed[i])??O[i].slice().sort((a,b)=>ol(b.m,x)-ol(a.m,x))[0];for(let j=0;j<N;j++)x[j]&=~y.m[j];}let opts=[];let best=x.reduce((s,t)=>s+pop(t),0),count=0,nodes=0,example=[]; const r=[];
function go(i,M,rem){nodes++;if(i===O.length){if(rem<best){best=rem;count=0;opts=[];}if(rem===best){count++;example=r.slice();opts.push(example);}return;}
let z=0;for(let k=i;k<O.length;k++){let max=0;for(let j=0;j<O[k].length;j++){const h=ol(M,O[k][j].m);if(h>max)max=h;if(k===i)B[i][j]=h;}z+=max;}if(rem-z>best)return;
const V=A[i];for(let k=0;k<O[i].length;k++){if(rem-z+(Math.max(...B[i])-B[i][k])>best)continue;const {r:a,m}=O[i][k];for(let j=0;j<N;j++)V[j]=M[j]&~m[j];r[i]=a;go(i+1,V,rem-B[i][k]);}}
go(0,root,I.length);return{L,p:Q.at(-1),best,count,nodes,example,opts};}
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73], F={5:1,11:10,17:5,31:2,41:37},result=[];let S=[];
for(const p of [41,59,67,73]){const r=compute(11,P.filter(q=>q<=p),S,F);S=r.example;result.push({p,minimum:r.best,count:r.count,nodes:r.nodes,one:r.example});}
return result;
}
const R=replay();
if(JSON.stringify(R.map(x=>[x.p,x.minimum,x.count]))!==JSON.stringify([[41,78,25],[59,63,3],[67,57,17],[73,51,6]]))throw Error('frontier');
```

Archive connections: [named exact hazard reversals](https://github.com/eliottcassidy2000/math/blob/0098951feaef834614ad76cc1493d296eb8957e1/research/gilbreath-shift-thirty-wheel-survivor-hazard-reversals.md), [near-miss targeted cover](https://github.com/eliottcassidy2000/math/blob/ffdc7594b688ac633a3beb0f12430f7463e30a4c/research/gilbreath-shift-thirty-near-miss-targeted-cover-frontier.md), and [matchable buffers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/locked-components-and-matchable-buffers.md) separate respectively which gaps matter, what a named repair buys, and which joint choices remain.
