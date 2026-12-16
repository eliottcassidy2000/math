# A flexible near-miss repair is cheaper than the pinned bank

In the [four shift-30 scans](https://github.com/eliottcassidy2000/math/blob/f4d8313f7d79e43e42b911e01c56396b4ad1dbf2/research/gilbreath-shift-thirty-four-completed-screen-union-and-near-miss-certificates.md), the first near miss supplied ten target half-offsets (32,95,161,191,236,242,285,294,312,324). The [particular five-prime bank](https://github.com/eliottcassidy2000/math/blob/36e8d984a4329a1b82f586cd97c8f98a8e6d890e/research/gilbreath-shift-thirty-targeted-wheel-global-coverage-price.md) covers these targets but sacrifices six other sites compared with the unrestricted optimal partial wheel. If any compatible assignment may cover the same ten sites, the exact premium is much lower:

| cap | Unrestricted minimum | Fixed five-prime assignment | Flexible ten-site constraint | Flexible optimal physical classes |
|---:|---:|---:|---:|---:|
| 59 | 57 | 63 | 59 | 5 |
| 67 | 51 | 57 | 52 | 2 |

At cap 59 one optimal physical start residue is 1125660154915134325243 modulo 1922760350154212639070. At cap 67 one is 7125468620009241165470563 modulo 7858321551080267055879090. These are direct search candidates. They do not certify primality of any endpoint or cover all other sites.

The exact branch-and-bound modifies the [physical wheel optimizer](https://github.com/eliottcassidy2000/math/blob/c4b8e8c9540df820fd4131af70cb9c0b310d7212/research/weil-gilbreath-shift-thirty-physical-wheel-frontier-through-73.md): in addition to the cardinality upper bound, discard whenever a named target is uncovered and occurs in no legal remaining prime option. Initialize the incumbent using the displayed feasible CRT starts, and retain every tie. The finite search visits 17,352 and 12,887 nodes at the two caps and gives the following independent integer replay.

```js
function replay(){

function compute(L,Q,seed,F){const E=Array.from({length:L},(_,j)=>[0,0,2,9,17,17,35][Math.min(j,6)]+30*j), I=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(i=>!E.includes(i)),N=Math.ceil(I.length/32),O=Q.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(e=>e%p!==r)&&(F[p]===undefined||F[p]===r)).map(r=>{const m=new Uint32Array(N);I.forEach((h,j)=>{if(h%p===r)m[j>>>5]|=1<<(j&31)});return{r,m};})),A=O.map(()=>new Uint32Array(N)),B=O.map(a=>new Uint8Array(a.length)),root=new Uint32Array(N);
const target=new Uint32Array(N);I.forEach((h,j)=>{if(F.targets.includes(h))target[j>>>5]|=1<<(j&31)});const suffix=[new Uint32Array(N)];for(let k=O.length-1;k>=0;k--){const B=suffix[0].slice();for(const x of O[k])for(let j=0;j<N;j++)B[j]|=x.m[j];suffix.unshift(B);}
I.forEach((h,j)=>root[j>>>5]|=1<<(j&31));function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0xf0f0f0f,0x1010101)>>>24;}function ol(x,y){let t=0;for(let j=0;j<N;j++)t+=pop(x[j]&y[j]);return t;}
let x=root.slice();for(let i=0;i<O.length;i++){const y=O[i].find(y=>y.r===seed[i])??O[i].slice().sort((a,b)=>ol(b.m,x)-ol(a.m,x))[0];for(let j=0;j<N;j++)x[j]&=~y.m[j];}if(x.some((v,j)=>v&target[j]))throw Error('bad seed');let opts=[];let best=x.reduce((s,t)=>s+pop(t),0),count=0,nodes=0,example=[]; const r=[];
function go(i,M,rem){nodes++;for(let j=0;j<N;j++)if(M[j]&target[j]&~suffix[i][j])return;if(i===O.length){if(rem<best){best=rem;count=0;opts=[];}if(rem===best){count++;example=r.slice();opts.push(example);}return;}
let z=0;for(let k=i;k<O.length;k++){let max=0;for(let j=0;j<O[k].length;j++){const h=ol(M,O[k][j].m);if(h>max)max=h;if(k===i)B[i][j]=h;}z+=max;}if(rem-z>best)return;
const V=A[i];for(let k=0;k<O[i].length;k++){if(rem-z+(Math.max(...B[i])-B[i][k])>best)continue;const {r:a,m}=O[i][k];for(let j=0;j<N;j++)V[j]=M[j]&~m[j];r[i]=a;go(i+1,V,rem-B[i][k]);}}
go(0,root,I.length);return{L,p:Q.at(-1),best,count,nodes,example,opts};}
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67],F={targets:[32,95,161,191,236,242,285,294,312,324]},out=[];for(const [p,w] of [[59,1125660154915134325243n],[67,7125468620009241165470563n]]){const Q=P.filter(q=>q<=p),S=Q.map(q=>Array.from({length:q},(_,i)=>i).find(i=>(w+2n*BigInt(i))%BigInt(q)===0n));const r=compute(11,Q,S,F);out.push({p,best:r.best,count:r.count,nodes:r.nodes,one:r.example})}return out;
}
const q=replay();
if(JSON.stringify(q.map(x=>[x.p,x.best,x.count]))!==JSON.stringify([[59,59,5],[67,52,2]]))throw Error("coverage");
```

Archive lenses: [target count and realizable CRT assignments](https://github.com/eliottcassidy2000/math/blob/ffdc7594b688ac633a3beb0f12430f7463e30a4c/research/gilbreath-shift-thirty-near-miss-targeted-cover-frontier.md), [unusual count rankings](https://github.com/eliottcassidy2000/math/blob/0098951feaef834614ad76cc1493d296eb8957e1/research/gilbreath-shift-thirty-wheel-survivor-hazard-reversals.md), and [conditional phase carry placement](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/locked-components-and-matchable-buffers.md) all separate a named goal from unnecessarily freezing its first witness.
