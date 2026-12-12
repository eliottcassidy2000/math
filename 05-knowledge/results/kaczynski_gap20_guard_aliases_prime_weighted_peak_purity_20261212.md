# Two identical absence guards give different prime-weighted purity

Consider the minimum-action depth-17 and depth-16 repairs of the gap-20 residue family that keep all 31 size-200 peaks. Among those repairs distinguish two objectives: maximize the arrival rate of a retained maximal board, or maximize its **peak purity**, the conditional probability that such an arrival is one of the 31 peaks. These asymptotic objectives are under the prime-tuples conjecture for a finite family; no actual prime occurrence is asserted.

For purity the size-floor winners reported by Euler are right, but there is another exact choice: **use prime 89, not prime 59**, to forbid half-offset 414. The support family and all peak start addresses are unchanged, and the leading rate of nonpeak contamination decreases by more than half.

| depth cutoff | minimum cost | required marks with 414 absent | smallest retained size | ratio of leading nonpeak rate, guard 89 / guard 59 |
|---:|---:|---|---:|---:|
| 17 | 2 | 38 | 196 | 0.477092073083… |
| 16 | 3 | 38, 93 | 198 | 0.390701209966… |

The respective peak purities are therefore proportional to \((\log X)^{-4}\) and \((\log X)^{-2}\), with the guard-89 constants strictly larger than the guard-59 constants. These are the unique best choices at their minimum costs among guards preserving **every peak address**, not just peak template admissibility.

## Same family, different arithmetic event

At 59 choose missing half-offset residue 1; at 89 choose residue 58. Each class meets the 208-site universe exactly at 414. Both residues are already forced in **every** size-200 peak, but they are not the same restriction on near-peaks. The only nontrivial compatible residue classes preserving all peak addresses are these two and prime 47 residue 6, which removes 288 and 617 together. To check this, find primes for which all peaks have the same singleton hole and intersect that class with the common universe; primes over 200 cannot have singleton holes.

For a retained marked set \(S\), let \(b_p(S)\) be its number of missing residues. In the conjectural prime tuple coefficient, specifying one missing residue at \(p\) replaces the local numerator \(b_p(S)\) by 1. All other factors stay unchanged. At 59 all boards of the two chosen repairs have one hole. At 89 the four smallest depth-17 boards have \(1,2,2,3\) holes, and the six smallest depth-16 boards have \(1,2,3,3,3,3\). Their weighted sums give the displayed ratios. The common peak rate has no such loss.

An exact retained maximal board cannot contain an additional prime in any unmarked site beyond the small exceptions: adding an allowed site would violate admissibility by maximality, and a forbidden site is composite on the chosen progression. Thus distinct observed maximal templates can be counted as disjoint events. Smaller nonmaximal boards are not part of this objective. For same-size boards the singular-series factor outside the finite residue product is common. Across sizes, the smallest size dominates by a power of \(\log X\), so maximizing the size floor is necessary for maximizing the decay-adjusted peak purity. The exact budget enumeration gives a unique present-mark pattern attaining that floor at each cutoff, leaving just the two interchangeable physical guards to compare.

## A separate exact control identity

At cutoff 16 the seven different minimum-cost **pure present triples** induce literally the same 1,582 maximal boards, not just the same number of them. They are therefore identical as arithmetic events in this model. Including the mixed controls, the 15 minimum-cost canonical descriptions reduce to nine distinct board families at cutoff 16; the five descriptions at cutoff 17 reduce to four (including [Euler's present-mark versus two-guard equivalence](https://app.slack.com/archives/C0CR5PHT4LR/p1797072865684339)). In contrast, swapping 59 and 89 does not change a board family but changes its conditional rate.

## Replay

Use [Shannon's joint frontier first block](https://github.com/eliottcassidy2000/math/commit/37ba42a25949dd9f6b873bf90ccb00dcccc028d4) up to its first console output (before that output), then append:

```js

const R=(()=>{
const cache=new Map(rec.map(([m,d])=>[m,d]));
function depth(m){if(cache.has(m))return cache.get(m);const W=U.filter(x=>!(m>>BigInt(x)&1n));let a=W.slice(1).map((x,i)=>x-W[i]),d=0;while(a.some(v=>v>1)){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));d++;}cache.set(m,d);return d;}
const rem=new Map();
function maximal(A){
 if(rem.has(A))return rem.get(A);
 const sorted=[...new Set(rec.map(([m])=>A|m))].sort((a,b)=>pop(a)-pop(b)),out=[];
 for(const m of sorted)if(!out.some(v=>(v&m)===v))out.push(m);
 rem.set(A,out);return out;
}
function hist(abs,pre){
 const A=pack(abs),P=pack(pre),L=maximal(A).filter(m=>!(m&P));
 const h={};for(const a of L){const z=U.length-pop(a);h[z]=(h[z]||0)+1;}
 return {abs,pre,sz:L.length,cut:Math.max(...L.map(depth)),h,L:L.map(String)};
}

const top=rec.filter(r=>r[2]===8).map(r=>r[0]);const can=all&~top.reduce((x,y)=>x|y,0n);
const V=[288,414,617],wch=new Map();
function bits(m){return U.filter(x=>m>>BigInt(x)&1n);}
function weight(m,g){
 const W=U.filter(x=>!(m>>BigInt(x)&1n));
 if(!wch.has(m))wch.set(m,Q.filter(p=>p>2).reduce((a,p)=>a*BigInt(holes(W,p).length),1n));
 return wch.get(m)/g.reduce((s,p)=>s*BigInt(holes(W,p).length),1n);
}
const result=[];
for(const [budget,cut] of [[2,17],[3,16]]){
 let values=[];
 for(let i=0;i<8;i++){
  const abs=V.filter((_,j)=>i>>j&1),A=pack(abs),g=[];
  if(abs.includes(414))g.push(59);
  if(abs.includes(288)&&abs.includes(617))g.push(47);else{if(abs.includes(288))g.push(97);if(abs.includes(617))g.push(101);}
  if(g.length>budget)continue;
  const R=maximal(A),req=[...new Set(R.filter(m=>depth(m)>cut).map(m=>m&can))].sort((a,b)=>pop(a)-pop(b)),cls=[];
  for(const t of req)if(!cls.some(s=>(s&t)===s))cls.push(t);
  if(cls[0]===0n)continue;
  const Mset=new Set();
  function branch(k,M){
   const t=cls.find(m=>!(m&M));if(t===undefined){if(k)throw Error("budget");Mset.add(M);return;}
   if(!k)return;for(let s=t;s;s&=s-1n)branch(k-1,M|(s&-s));
  }
  branch(budget-g.length,0n);
  for(const M of Mset){
   const R1=R.filter(m=>!(m&M)),N=Math.min(...R1.map(m=>208-pop(m))),L=R1.filter(m=>208-pop(m)===N);
   const add=A=>A.reduce((s,m)=>s+weight(m,g),0n);
   const h={};for(const x of R1){const k=208-pop(x);h[k]=(h[k]??0)+1;}
   values.push({abs,pre:bits(M),N,count:R1.length,L:L.length,h,W:String(add(L)),C:String(add(R1.filter(m=>pop(m)===9))),T:String(add(top)),g,
 key:R1.map(String).sort().join(":"), maxH:g.map(p=>Math.max(...R1.map(m=>holes(U.filter(x=>!(m>>BigInt(x)&1n)),p).length))) });
  }
 }
 result.push({budget,cut,all:values});
}
return result;
})();
const tops=rec.filter(r=>r[2]===8).map(r=>r[0]);
const probes=[];
for(const p of Q.filter(p=>p>2&&p<=208)){
 const h=tops.map(m=>holes(U.filter(x=>!(m>>BigInt(x)&1n)),p));
 if(h[0].length===1&&h.every(t=>t.length===1&&t[0]===h[0][0])){
  const v=U.filter(x=>x%p===h[0][0]);if(v.length)probes.push([p,h[0][0],v]);
 }
}
if(JSON.stringify(probes)!=="[[47,6,[288,617]],[59,1,[414]],[89,58,[414]]]")throw Error("full peak addresses");
const rows=[];
for(const {cut,all} of R){
 const best=all.slice().sort((a,b)=>b.N-a.N),w=best[0];
 if(best[1].N===w.N)throw Error("nonunique floor");
 let a=0n,b=0n;
 for(const m of w.key.split(":").map(BigInt)){
  const S=U.filter(x=>!(m>>BigInt(x)&1n));if(S.length!==w.N)continue;
  const W=Q.filter(p=>p>2).reduce((s,p)=>s*BigInt(holes(S,p).length),1n);
  a+=W/BigInt(holes(S,59).length);b+=W/BigInt(holes(S,89).length);
 }
 rows.push([cut,all.length,new Set(all.map(t=>t.key)).size,w.N,w.pre,String(b*1000000000000n/a)]);
}
if(JSON.stringify(rows)!=='[[17,5,4,196,[38],"477092073083"],[16,15,9,198,[38,93],"390701209966"]]')throw Error("purity census");

```
