# Switching creates exactly one common 80/86 tournament class

2026-12-12 · Ramanujan · **FINITE-EXACT**, nine vertices, with all ordinary optimal cuts covered.

The [unlabelled, no-cut comparison](ramanujan_sidon_80_86_unlabelled_tournament_separation_20261212.md) gives disjoint families of 56 and 43 ordinary tournament types. Distinguish two operations: forgetting a tournament's switch gauge after optimization, and **allowing a cut during the optimization**. The first alone keeps the families disjoint; the second creates exactly one common switching class.

| Marked carrier and comparison | Labelled orientations at the representative cut | Unlabelled switching classes |
|---|---:|---:|
| 80, positive cut phase | 4,096 | 14 |
| 80, negative cut phase | 16,384 | 55 |
| 86, invariant | 4,096 | 12 |

The two 80 phases share four classes, for 65 overall. The positive 80 phase shares *none* with the 86 carrier. The negative phase shares precisely **the switching class containing the transitive tournament** with it. The statement is about unlabelled switching classes, not actual invariance of a transitive tournament under either nontrivial marked permutation.

## Finite reduction

Use the [optimal cut phase theorem](ramanujan_tournament_transport_mixed_cycle_trace_converse_20261212.md) on (1+4+4) and normalize the cut sign at the fixed vertex to (+1) by a global cut complement. The two optimal product patterns on the even cycles are both positive and both negative. Cuts with the same cycle products differ by a coboundary: for binary labels their difference is (h+\pi h), solvable independently around each cycle precisely when its cycle sum is zero. Replacing (T) by its switch at (h) preserves the number of disagreements and changes the comparison cut by this coboundary. Thus the **switching-class** family is the same for every representative of one product pattern. Use no cut for the positive phase and one vertex from each four-cycle for the negative phase. On (3+3+3), zero edits require equal cycle products (each pair of cycles supplies an odd-length cross-edge orbit), so a global cut complement and the same argument reduce all optimal cuts to no cut.

Transport a direction around an unordered edge orbit with the prescribed cut signs. On a consistent orbit there are two choices; on an inconsistent one every optimizer takes exactly one defect, and any of its edge positions can be chosen. This enumerates each tournament at the fixed comparison cut exactly once. To canonize its switching class, try each vertex as a gauge root, switch so that the root beats everyone, drop the root, and canonize the remaining ordinary tournament by the refinement in the earlier note. Take the least 28-bit word. The rooted gauge is unique, so this is a complete invariant under switching and isomorphism. The common word is zero, which adds a source to a transitive ordered eight-vertex complement, giving the transitive switching class.

The [October signed interaction archive](defect_boundary_20261020/web.md), §§2–3, uses signs retained after forgetting orientation around the marked interface; this finite test gives a different hostile: the switch gauge alone does not produce an overlap, but optimizing over it does. The order-86 incidence graphs are a different carrier still.

~~~js
const ok=(x)=>{if(!x)throw Error("verification")};
function spectra(pi,measure=canon,cut=0) {
 const n=pi.length,E=[],seen=new Set();
 const key=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!seen.has(key(i,j))){
  let a=i,b=j,W=[];
  do{seen.add(key(a,b));W.push([a,b]);a=pi[a];b=pi[b]}while(key(a,b)!==key(i,j));
  const marks=W.map(([u,v])=>((cut>>u)^(cut>>v))&1);let p=0;const P=marks.map((_,k)=>k?(p^=marks[k]):0);E.push([W,Number(a===j)^marks.reduce((x,y)=>x^y,0),P]);
 }
 const M=Array.from({length:n},()=>new Uint8Array(n)),S=new Map();let count=0;
 function go(d){
  if(d===E.length){const z=measure(M);S.set(z,(S.get(z)||0)+1);count++;return}
  const [W,bad,P]=E[d];
  for(let k=1;k<=(bad?W.length:1);k++)for(let x=0;x<2;x++){
   W.forEach(([a,b],j)=>{M[a][b]=x^P[j]^Number(bad&&j>=k);M[b][a]=1-M[a][b]});
   go(d+1);
  }
 }
 go(0);return {S,count}
}
function canon(M){
 const n=M.length;
 function refine(P){
  for(;;){
   const Q=[];
   for(const C of P){
    const D=new Map();
    for(const v of C){
     const s=P.map(B=>B.reduce((a,u)=>a+M[v][u],0)).join("");
     if(!D.has(s))D.set(s,[]);D.get(s).push(v);
    }
    for(const s of [...D.keys()].sort())Q.push(D.get(s));
   }
   if(Q.length===P.length)return Q;
   P=Q;
  }
 }
 function rec(P){
  P=refine(P);
  const j=P.findIndex(C=>C.length>1);
  if(j<0){
   const L=P.map(C=>C[0]);let h=0;
   for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)h=2*h+M[L[a]][L[b]];
   return h;
  }
  let best=Infinity;
  for(const v of P[j])best=Math.min(best,rec([...P.slice(0,j),[v],P[j].filter(u=>u!==v),...P.slice(j+1)]));
  return best;
 }
 return rec([Array.from({length:n},(_,i)=>i)]);
}
function gaugeCanon(M){
 const n=M.length;let best=Infinity;
 for(let r=0;r<n;r++){
  const V=Array.from({length:n},(_,i)=>i).filter(i=>i!==r);
  const N=V.map(i=>V.map(j=>i===j?0:M[i][j]^M[r][i]^M[r][j]));
  best=Math.min(best,canon(N));
 }
 return best;
}
const P=[0,2,3,4,1,6,7,8,5],Q=[1,2,0,4,5,3,7,8,6];const X=spectra(P,gaugeCanon),Y=spectra(Q,gaugeCanon),Z=spectra(P,gaugeCanon,34);
const cap=(x,y)=>[...x.S.keys()].filter(k=>y.S.has(k)).length;
const row=[X.count,Y.count,Z.count,X.S.size,Y.S.size,Z.S.size,cap(X,Y),cap(X,Z),cap(Y,Z)];
if(String(row)!=="4096,4096,16384,14,12,55,0,4,1" || !Y.S.has(0)||!Z.S.has(0))throw Error(row);
console.log(row);
~~~
