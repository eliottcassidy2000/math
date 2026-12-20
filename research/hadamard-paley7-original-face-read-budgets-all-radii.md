# Exact and bounded radii for original face reads on Paley(7)

The board supplied to the decoder is a labelled Paley(7) after some arc reversals. It can supplement that board with cyclicity bits at fixed triples of the **original** board. These bits are the elliptic branch-type bits in [Weil's octad dictionary](https://github.com/eliottcassidy2000/math/blob/f0c9f7376277260c005ae3917eb062c5eea3ff41/research/weil-paley7-torus-projective-octad-elliptic-branch-type.md); the read budget is not a query of the corrupted board.

| Reversal promise | Optimal number of trusted face reads |
|---|---:|
| Exactly 0–2 or 19–21 | 0 |
| Exactly 3–5 or 16–18 | 7 |
| Exactly 6 or 15 | 8 |
| Exactly 7–14 | 11 |
| At most 0–2 | 0 |
| At most 3 | 7 |
| At most 4 | 9 |
| At most 5–10 | 11 |
| At most 11 or more | Impossible using only faces |

This contrasts with the [arrow-only result](https://github.com/eliottcassidy2000/math/blob/15b1f0402cb8212991bd4f2536af87e5ffb35f0e/research/euler-paley7-fixed-reads-all-radii.md), whose exact-radius optimum is flat at nine throughout 3–18. It extends [the mixed chart at small exact radii](https://github.com/eliottcassidy2000/math/blob/503017fd4826db807d4a435aa5194321611ec5a9/research/hadamard-paley7-fixed-arc-and-face-read-frontiers.md).

Proof. Exact radius r allows a confusion of two original binary words iff their distance d is even and d≤2 min(r,21−r): flip half of the differing coordinates relative to either word, then pad with common coordinates. Radius **at most** r allows confusion iff d≤2r. For either model a fixed face bank must intersect every admissible pair's support of changed faces. The largest positive even arc distance is 14, and the minimum positive arc distance is 6. Each pair of distinct unsigned words supplies two originals of each arrow-distance parity choice across the two converse lifts, so by exact radius 7 this is full unsigned identification; at most 5 already forces full unsigned identification (one of d and 21−d is at most 10). At most 11 permits the two converse candidates at distance 21, which have identical face bits and no possible repair. In the exact model converse words have opposite Hamming-distance parity to the supplied word and never compete.

The exhaustive code below checks actual fixed banks and rules out one fewer read by full hitting-set recursion, using physical S7 symmetry to preselect coordinate 0. It works with the 35 numbered triple coordinates in lexicographic order. The at-most-four result uses 1,260 distinct face supports; exact-six uses 3,990; full unsigned identification uses 4,305. The exact 3–4 and bounded-three cases are in the small-radius proof above.

```js
const E=[], T=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)E.push([i,j]);let ind=(i,j)=>E.findIndex(([a,b])=>a===i&&b===j);for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)T.push([ind(i,j),ind(j,k),ind(i,k)]);function* perm(a,k=0){if(k===a.length){yield a;return;} for(let j=k;j<a.length;j++){[a[k],a[j]]=[a[j],a[k]];yield*perm(a,k+1);[a[k],a[j]]=[a[j],a[k]];}}const pc=x=>{let n=0;while(x){x&=x-(typeof x==="bigint"?1n:1);n++}return n};const B=new Set();for(let p of perm([0,1,2,3,4,5,6])) B.add(E.reduce((x,[i,j],k)=>x|(+[1,2,4].includes((p[j]-p[i]+7)%7)<<k),0));const f=s=>T.reduce((v,[i,j,k],l)=>v|(( (((s>>i)^(s>>j))&1)===0 && (((s>>i)^(s>>k))&1)===1)?1n<<BigInt(l):0n),0n);const A=[...B],F=A.map(f); 

const AA=[...B],FF=AA.map(f);
function prepare(test){
const CM=new Set();for(let i=0;i<AA.length;i++)for(let j=0;j<i;j++) {const d=pc(AA[i]^AA[j]); if(test(d))CM.add(FF[i]^FF[j]);}
if(CM.has(0n))throw Error('converse ambiguity');
const C=[...CM].sort((a,b)=>pc(a)-pc(b));

const CL=Int32Array.from(C.map(x=>Number(x&0xffffffffn))),CH=Int32Array.from(C.map(x=>Number(x>>32n)));
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
const N=C.length, bins=Array.from({length:12},()=>new Int32Array(N));
function solve(k){
let nodes=0;
function dfs(lo,hi,al,ah,dep,need){
++nodes;if(!need)return {lo,hi};
if(!dep)return null;
const P=bins[dep],Q=bins[dep-1]; let bl=0,bh=0,min=36;
for(let j=0;j<need;j++){let i=P[j],x=CL[i]&al,y=CH[i]&ah,d=pop(x)+pop(y);
if(d<min){if(!d)return null; min=d;bl=x;bh=y;if(d===1)break;}}
if(dep===1){for(let j=0;j<need;j++){const i=P[j];bl&=CL[i];bh&=CH[i];if(!bl&&!bh)return null;}if(bl)return {lo:lo|(bl&-bl),hi};return {lo,hi:hi|(bh&-bh)};}
while(bl||bh){const x=bl&-bl,y=bl?0:bh&-bh;bl^=x;bh^=y;al^=x;ah^=y;
let n=0;for(let j=0;j<need;j++){const i=P[j];if(!(CL[i]&x)&&!(CH[i]&y))Q[n++]=i;}
const r=dfs(lo|x,hi|y,al,ah,dep-1,n);if(r)return r;}
return null;
}
let n=0;for(let i=0;i<N;i++)if(!(CL[i]&1))bins[k-1][n++]=i;
const r=dfs(1,0,-2,7,k-1,n); return {k,r,nodes};
}
return {N,solve};
}

const cases=[
 ["exact5", d=>d<=10 && !(d%2),7, 2**0+2**5+2**19+2**6+2**7+2**20+2**21,0,null],
 ["exact6", d=>d<=12 && !(d%2),8,100696111,0,3990],
 ["exact7", d=>d<=14 && !(d%2),11,38150703,0,4305],
 ["bounded4", d=>d<=8,9,-2111823475,0,1260],
 ["bounded5", d=>d<=10,11,37783247,0,4305]
];
if(Math.max(...AA.flatMap((a,i)=>AA.slice(0,i).map(b=>pc(a^b))).filter(d=>!(d%2)))!==14) throw Error('max even');
for(const [name,test,k,lo,hi,expected] of cases){
 const {N,solve}=prepare(test); if(expected!==null && expected!==N)throw Error(name+' N');
 if(popcount(lo)+popcount(hi)!==k)throw Error(name+' bank size');
 const Q=BigInt(lo>>>0)|(BigInt(hi)<<32n);
 for(let i=0;i<AA.length;i++)for(let j=0;j<i;j++)if(test(pc(AA[i]^AA[j]))&&!(Q&(FF[i]^FF[j])))throw Error(name+' bad bank');
 const r=solve(k-1); if(r.r)throw Error(name+' smaller bank'); console.log(name,N,k,r.nodes);
}
function popcount(x){let n=0;while(x){x&=x-1;n++;}return n}

```
