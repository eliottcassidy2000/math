# Named waiver capacity among the 410 Gold32 optimal planes

The [sharp Gold32 Walsh bound](https://github.com/eliottcassidy2000/math/blob/1698d4d376245a9f2d8129acd836463c16d42b39/research/elliptic-six-erasure-gold32-walsh-blocking-margin.md) gives 410 planes attaining 14 residual competitors. [Euler's incidence census](https://github.com/eliottcassidy2000/math/blob/4ec9e3b694d07e43a3a48f64f768da7cfc2714f8/research/euler-elliptic-gold32-optimal-plane-competitor-incidence.md) shows that individual competitor identities matter. Here is the sharp joint question: **a single waived list of at most K residual words serves how many of the 410 optimal planes?** The scope excludes all other planes and carriers.

| Waiver size K | Maximum planes with one list | Number of maximizing plane families |
|---|---:|---:|
| 14 through 17 | 1 | 410 |
| 18 or 19 | 2 | 120 |
| 20 | 2 | 695 |
| 21 | 2 | 935 |
| 22 | 3 | 45 |
| 23 | 4 | 20 |
| 24 | 4 | 70 |

The final column counts plane families, not lists (a list larger than the union can have arbitrary spare words). All 410 named bad sets are distinct. Two different optimal planes need a combined list of at least 18, and three first become possible at 22. The union of the bad sets for planes with nonzero forms {1027,1202,177}, {1183,1202,45}, {1202,1551,701}, {1202,1683,545} is an explicit 23-word waiver list for four planes.

## Exact join

Rebuild the 410 planes from the Walsh characterization: two forms scoring −12 and their sum scoring −10. Compute each 14-point residual set in the 90 named quotient representatives. A pair can occur in a K-family iff the pairwise union has size ≤K; this is used only to restrict candidates. Extend an increasing list of compatible planes, keeping the **actual union** and testing it on each extension. The latter condition is essential: pairwise compatibility does not ensure the whole family. Every feasible family is enumerated once, and branches with too few remaining names to tie the current maximum are safe to remove. This analysis is finite and restricted to optimal planes in the pinned Gold carrier.

```js
const cap=(()=>{
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c};
const tr=x=>{let s=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);s^=y}return s};
const G=[];
for(let i=0;i<11;i++){
 let w=0;
 for(let x=0;x<32;x++){
  let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;
  w|=y<<x;
 }
 G.push(w);
}
const W=[0];for(let g of G)W.push(...W.map(x=>x^g));
const t=35,a=W[t];
const B=W.flatMap((w,i)=>i&&i!==t&&i<(i^t)&&pc(w&~a)<7?[i]:[]);
if(B.length!==90||B.some(i=>pc(W[i]&~a)!==6))throw Error("residual set");
const score=new Map(),H={};
for(let f=1;f<2048;f++)if(!(pc(f&t)&1)){
 let v=B.reduce((s,u)=>s+1-2*(pc(f&u)&1),0);
 score.set(f,v);H[v]=(H[v]||0)+1;
}
const L=[...score.keys()].filter(x=>score.get(x)===-12);
if(Math.min(...score.values())!==-12||L.length!==70)throw Error("minimum Walsh layer");
let hits=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const m=score.get(L[i]^L[j]);
 if(m===-12)throw Error("additive triple");
 if(m===-10)hits++;
}
if(hits!==410||[11,1028,11^1028].reduce((s,f)=>s+score.get(f),0)!==-34)throw Error("sharp count");

const E=[],badset=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j],L[i]^L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
const Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};

for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}

let cap=[];
for(let K=14;K<=24;K++){
 const adj=E.map((_,i)=>E.map((_,j)=>j>i&&pop(badset[i]|badset[j])<=K?j:-1).filter(j=>j>=0));
 let mx=0,count=0,best;
 function go(S,T,U){if(S.length>mx){mx=S.length;count=0;best={S:S.map(i=>E[i]),u:pop(U)}}if(S.length===mx)count++;for(let i=0;i<T.length;i++){if(S.length+T.length-i<mx)break;let j=T[i],V=U|badset[j];if(pop(V)>K)continue;let A=new Set(adj[j]);go([...S,j],T.slice(i+1).filter(k=>A.has(k)),V);}}
 go([],E.map((_,i)=>i),0n);cap.push({K,mx,count,best});
}
return cap;
})();
if(String(cap.map(x=>x.mx))!=="1,1,1,1,2,2,2,2,3,4,4"||
   String(cap.map(x=>x.count))!=="410,410,410,410,120,120,695,935,45,20,70")throw Error("frontier");
console.log(cap);
```

The [named full-wheel covering lemma](https://github.com/eliottcassidy2000/math/blob/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e/research/gilbreath-full-wheels-general-width-near-half-arity.md) keeps exact owners across competing masks. The [Golay puncture hyperplane](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md) similarly distinguishes labels from their count. The [higher-order named repair](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) is a direct analogue of the need to test the whole union, not merely pairwise feasibility.
