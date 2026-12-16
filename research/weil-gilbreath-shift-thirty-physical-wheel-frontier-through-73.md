# Shift 30: exact physical partial-wheel frontiers through 73

The shift-30 positive half-gap template can protect eleven or twelve prescribed endpoints; it cannot protect thirteen for starts above 7. The [local window and early replay](https://github.com/eliottcassidy2000/math/blob/0842b6464ce9ebf6060f2251dfe989a3b6974792/research/weil-gilbreath-flat-tail-six-prime-window-and-shift-thirty.md) and the [sharper independent primorial-or-double law](https://github.com/eliottcassidy2000/math/blob/290481a678bba6622e05055c747b7cb20fe7ccd0/research/gilbreath-constant-tail-all-length-primorial-shift-law.md) concern the shift. The table below instead optimizes the **start CRT residue** after fixing it. It is not a search for a complete covering bank.

At each odd prime p≤cap choose the unique half-offset residue ruled out by the physical start modulo p, avoiding the protected endpoints. There are 325 odd interior sites to cover in the eleven-endpoint case and 354 in the twelve-endpoint case. Each table cell is **minimum unresolved / number of optimizing start classes / number of classes optimal at the preceding cap that extend to a current optimum**. The third number counts each prefix class once, not each extending full class. Distinct histories are distinct physical classes, even if their remaining sets coincide.

| Cap | Eleven endpoints | Twelve endpoints |
|---:|---:|---:|
| 3 | 213 / 1 / — | 232 / 1 / — |
| 5 | 168 / 1 / 1 | 183 / 1 / 1 |
| 7 | 143 / 2 / 1 | 155 / 1 / 0 |
| 11 | 128 / 1 / 1 | 140 / 5 / 1 |
| 13 | 115 / 1 / 1 | 127 / 4 / 3 |
| 17 | 105 / 1 / 1 | 117 / 2 / 2 |
| 19 | 98 / 2 / 1 | 109 / 10 / 2 |
| 23 | 91 / 2 / 1 | 101 / 2 / 2 |
| 29 | 86 / 10 / 2 | 95 / 4 / 2 |
| 31 | 81 / 12 / 6 | 90 / 12 / 4 |
| 37 | 76 / 3 / 3 | 86 / 91 / 12 |
| 41 | 72 / 3 / 3 | 81 / 18 / 16 |
| 43 | 68 / 2 / 2 | 76 / 3 / 3 |
| 47 | 64 / 2 / 2 | 71 / 2 / 2 |
| 53 | 61 / 23 / 2 | 67 / 2 / 2 |
| 59 | 57 / 2 / 2 | 64 / 21 / 2 |
| 61 | 54 / 18 / 2 | 60 / 4 / 4 |
| 67 | 51 / 24 / 16 | 57 / 13 / 4 |
| 71 | 48 / 61 / 22 | 54 / 58 / 13 |
| 73 | 45 / 36 / 30 | 51 / 78 / 55 |

The first irrevocable greedy failure occurs already at cap 7 in the twelve-endpoint case. The endpoint constraints force excluded half-offset residues 1 mod 3 and 3 mod 7. At cap 5, excluding 3 mod 5 beats excluding 1 mod 5, yielding 183 instead of 184. With the mod-7 condition installed, the order reverses: 156 instead of 155. One unit of temporary debt buys the unique best extension. The eleven-endpoint case has at least one adjacent-stage link at every step through 73, which does not assert that there is a single path optimal at every cap.

The pruning rule is exact: let U be the uncovered sites at a node. For each remaining prime take the largest cardinality of its intersection with U over individually legal residues. Their sum is an upper bound on possible future cover, even if the optimizing sets overlap. If the bound cannot reach the incumbent, discard; if it can tie, retain. This preserves every optimal physical class. It is distinct from the [joint-conflict hypergraph](https://github.com/eliottcassidy2000/math/blob/71d0cc6dc6a5b8fab355edbaf55bc6b29b3dce8b/research/ramanujan-gilbreath-optional-prime-conflict-hypergraph.md) and [random deeper wheel hazards](https://github.com/eliottcassidy2000/math/blob/0098951feaef834614ad76cc1493d296eb8957e1/research/gilbreath-shift-thirty-wheel-survivor-hazard-reversals.md): optimizing count is useful for deterministic support compression, not a complete estimate of prime occurrence or even of weighted survival. The [three actual shift-15 successes](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) motivate these exact smaller partial-wheel targets.

## Replay in JavaScript

```js
function compute(L,Q,seed){const E=Array.from({length:L},(_,j)=>[0,0,2,9,17,17,35][Math.min(j,6)]+30*j), I=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(i=>!E.includes(i)),N=Math.ceil(I.length/32),O=Q.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(e=>e%p!==r)).map(r=>{const m=new Uint32Array(N);I.forEach((h,j)=>{if(h%p===r)m[j>>>5]|=1<<(j&31)});return{r,m};})),A=O.map(()=>new Uint32Array(N)),B=O.map(a=>new Uint8Array(a.length)),root=new Uint32Array(N);
I.forEach((h,j)=>root[j>>>5]|=1<<(j&31));function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0xf0f0f0f,0x1010101)>>>24;}function ol(x,y){let t=0;for(let j=0;j<N;j++)t+=pop(x[j]&y[j]);return t;}
let x=root.slice();for(let i=0;i<O.length;i++){const y=O[i].find(y=>y.r===seed[i])??O[i].slice().sort((a,b)=>ol(b.m,x)-ol(a.m,x))[0];for(let j=0;j<N;j++)x[j]&=~y.m[j];}let opts=[];let best=x.reduce((s,t)=>s+pop(t),0),count=0,nodes=0,example=[]; const r=[];
function go(i,M,rem){nodes++;if(i===O.length){if(rem<best){best=rem;count=0;opts=[];}if(rem===best){count++;example=r.slice();opts.push(example);}return;}
let z=0;for(let k=i;k<O.length;k++){let max=0;for(let j=0;j<O[k].length;j++){const h=ol(M,O[k][j].m);if(h>max)max=h;if(k===i)B[i][j]=h;}z+=max;}if(rem-z>best)return;
const V=A[i];for(let k=0;k<O[i].length;k++){if(rem-z+(Math.max(...B[i])-B[i][k])>best)continue;const {r:a,m}=O[i][k];for(let j=0;j<N;j++)V[j]=M[j]&~m[j];r[i]=a;go(i+1,V,rem-B[i][k]);}}
go(0,root,I.length);return{L,p:Q.at(-1),best,count,nodes,example,opts};}
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
for(const L of [11,12]){
 let prev=null,j=0;
 for(const p of P){
  const r=compute(L,P.slice(0,++j),prev?.example??[]);
  const extend=prev?new Set(r.opts
   .filter(x=>prev.opts.some(y=>y.every((t,i)=>t===x[i])))
   .map(x=>x.slice(0,-1).join())).size:null;
  console.log(L,p,r.best,r.count,extend); prev=r;
 }
}
```
