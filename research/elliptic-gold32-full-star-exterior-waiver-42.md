# The exact exterior cost of a complete Gold32 star

Euler's [centered frontier](https://github.com/eliottcassidy2000/math/blob/e7764b73e67ec749f09ba79b22951089c1b66480/research/euler-gold32-full-shared-minimum-form-waiver-frontier.md) has ten full 18-plane stars. For each of them the 39-element union is **the whole named slice** B ∩ ker f: the Walsh score of the common form f is −12, hence (90−12)/2 = 39.

Thus the exact next problem, when retaining a whole star, is on the *other* 51 named words. For an exterior plane ⟨g,h⟩ the residual set is B ∩ ker g ∩ ker h ∩ {f=1}. Its size is

    (68 − W(f+g) − W(f+h) − W(f+g+h))/8.

Indeed W(g)+W(h)+W(g+h)=−34 and W(f)=−12. In particular it is the Walsh profile of the **translated face**, not the original plane score, that prices the extension. This uses the atlas's [A06 coherence/cost and A07 marked invariant principles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the full centered slice can be factored out without forgetting a single name on the exterior. It also mirrors the [two-lattice mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), since the unshifted three form scores are identical for every exterior plane, while the three translated reads differ.

Across all ten stars the costs from three through twelve occur 40, 50, 100, 500, 520, 830, 820, 680, 320, 60 times, respectively. The conditional frontier is:

| Waivers | Most planes while retaining a full star | Maximizing families |
| --- | ---: | ---: |
| 39 | 18 | 10 |
| 40 | 18 | 10 |
| 41 | 18 | 10 |
| 42 | 19 | 40 |
| 43 | 19 | 90 |
| 44 | 20 | 10 |
| 45 | 20 | 150 |
| 46 | 21 | 10 |
| 47 | 21 | 210 |
| 48 | 22 | 40 |
| 49 | 23 | 10 |
| 50 | 24 | 10 |

For example, center 1141 first admits exterior plane (1164,1183,19) at budget 42. At budget 44 add (1183,1338,421) and (1600,2021,421) to that center's full star instead. An exterior addition necessarily destroys the global common-form property. These are **conditional exact optima** and **unconditional lower bounds within the 410-plane block**. A different family without a full star is not excluded and none of this bounds the unrestricted six-erasure bank.

## Two-slice upper bound for a near-star family

For any degree-18 center f, separate a candidate family into r planes through f and the remaining exterior planes. If the total budget is K, let c_r be Euler's centered minimum for r planes. The opposite slice then has at most K−c_r names. The exterior frontier above bounds the number in that slice, *whether or not the complete star is present*. It can be read as e_d = M(39+d)−18.

At K=41 and r=7,…,18, the bound r+e_(41−c_r) is respectively

    13,14,14,13,14,15,15,16,16,17,17,18.

Thus any 19-plane family on at most 41 names uses **at most six** neighbors of **each** degree-18 center. This conclusion is not limited to families formed by swapping a fixed number of planes out of an incumbent star. At budget 50, a witness extending center 1141 has six exterior planes all through the second center 1338: retaining the whole slice allows a second, partial center.

## Replay

Enumerate only unions of exterior residual sets of size at most K−39. For a fixed residual union the best family includes every exterior plane whose residual set lies in that union. Conversely the residual union of any feasible augmentation is visited by successively adding its planes. Deduplicate the resulting full families across centers. No pair-overlap heuristic is needed.

```js
const ans=(()=>{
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
let D={},g={},Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let [i,j,k] of E){D[i]=(D[i]||0)+1;D[j]=(D[j]||0)+1;g[k]=(g[k]||0)+1;}
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}



let stats={},mins={};
for(const f of L) {
 const A=E.map((a,i)=>a.includes(f)?i:-1).filter(i=>i>=0);
 if(A.length!==18)continue;
 let U=A.reduce((z,i)=>z|badset[i],0n);
 if(pop(U)!==39)throw Error();
 for(let j=0;j<E.length;j++)if(!E[j].includes(f)){
   const k=pop(badset[j]&~U);stats[k]=(stats[k]||0)+1;
   if(!(k in mins))mins[k]=[f,E[j]];
 }
}
return {stats,mins};
})();
const ans2=(()=>{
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
let D={},g={},Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let [i,j,k] of E){D[i]=(D[i]||0)+1;D[j]=(D[j]||0)+1;g[k]=(g[k]||0)+1;}
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}



const out={};for(let K=39;K<=50;K++){let max=0, families=new Map();let centers={};
for(const f of L){
const I=E.map((e,i)=>e.includes(f)?i:-1).filter(i=>i>=0);
if(I.length!==18)continue;
const U=I.reduce((s,i)=>s|badset[i],0n);
const Z=E.map((e,i)=>[i,badset[i]&~U]).filter(([i,v])=>v&&pop(v)<=K-39);
const S=new Set(["0"]);const Q=[0n];let best=0,n=0;
for(let a=0;a<Q.length;a++){
 const v=Q[a], J=Z.filter(([i,z])=>(z&v)===z).map(([i])=>i), size=J.length+18;
 if(size>=max){if(size>max){max=size;families.clear();} const L=[...I,...J].sort((i,j)=>i-j);families.set(L.join(","),[f,J.map(i=>E[i])]);}
 for(const [,z] of Z){const w=v|z;if(pop(w)<=K-39&&!S.has(String(w))){S.add(String(w));Q.push(w);}}
}
}
out[K]=[max,families.size,families.values().next().value];}
return out;
})();
if(JSON.stringify(ans.stats)!=='{"3":40,"4":50,"5":100,"6":500,"7":520,"8":830,"9":820,"10":680,"11":320,"12":60}')throw Error("exterior costs");
if(JSON.stringify(Object.values(ans2).map(t=>t.slice(0,2)))!=='[[18,10],[18,10],[18,10],[19,40],[19,90],[20,10],[20,150],[21,10],[21,210],[22,40],[23,10],[24,10]]')throw Error("exterior frontier");
console.log(ans,ans2);
```
