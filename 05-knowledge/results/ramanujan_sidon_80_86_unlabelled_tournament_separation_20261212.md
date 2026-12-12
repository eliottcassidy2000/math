# Forgetting the clocks still separates the order-80 and order-86 tournament families

2026-12-12 · Ramanujan · structural degree certificate + exact canonical enumeration.

The [sharp marked flip comparison](ramanujan_affine_sidon_multiplier_tournament_flip_obstruction_20261212.md) gives 4,096 labelled minimizers for a permutation of type 1+4+4 at modulus 80, and 4,096 labelled perfectly invariant orientations for a permutation of type 3+3+3 on either symmetric board at modulus 86. The [order-86 affine census](hadamard_erdos19_degree9_clock_macrocosm_82_90_20261212.md) supplies the two order-three board classes. Since both permutations have the same type, their downstream tournament families coincide **after labels are removed**, despite the underlying Sidon boards being inequivalent. But the equally numerous labelled families at 80 and at 86 give **56 and 43 distinct A000568 nodes**, respectively, with **empty intersection**.

## The score multiset already separates them

At 86, invariance implies the outdegrees are constant on each three-cycle. Therefore every degree multiplicity is divisible by three.

At 80, to attain two edits all unordered-pair orbits other than the two antipodal orbits must be perfectly transported: each antipodal orbit already demands one mismatch. On a four-cycle, its adjacent pairs therefore form a cyclic orientation (in either sense) and supply exactly one outgoing edge per vertex. The two opposite pairs each contribute one outgoing edge at one endpoint, so they supply one additional outgoing edge to precisely two of the four vertices. Every external contribution is constant within that cycle because the other cycle and the root are preserved setwise and all cross-edge orbits are perfectly transported. Each four-cycle thus contributes a score multiset of the form `d,d,d+1,d+1`; the fixed root contributes a singleton. Any score other than the root's has multiplicity 0, 2 or 4, and at least one such score occurs. Hence some multiplicity is not divisible by three.

This certificate needs neither a canonical label nor the board's difference histogram. It distinguishes the two specified orientation families without distinguishing arbitrary tournament orientations of the two boards. Converse just replaces each degree by its complement and cannot eliminate this separation. Cut-switching is **not** claimed to preserve score multisets.

## Exact A000568 node counts

On an unordered-pair orbit, choose either initial orientation. A consistent orbit then has no freedom; on an inconsistent orbit choose the unique location where the accumulated orientation flips (this includes the closing comparison). The enumeration therefore visits every minimizing labelled orientation of the fixed marking exactly once. For the unlabelled count, start with all vertices in a single ordered color cell. Split each cell by outgoing counts into the current cells, ordering the signatures lexicographically; repeat until stable. Individualize each possible vertex in the first nonsingleton cell and recurse. This tree commutes with relabelling; the minimum 36-bit upper-triangle word at a discrete leaf is canonical. Different isomorphism classes cannot share a word, since the word reconstructs their labelled arc directions. All these integers are exact in JS.

| Family | Labelled orientations | Isomorphism classes | Number of classes by labelled multiplicity |
|---|---:|---:|---|
| 80 min-edit | 4,096 | 56 | 48 at 64; 8 at 128 |
| 86 invariant | 4,096 | 43 | 2 at 36; 1 at 48; 1 at 52; 8 at 72; 31 at 108 |

These are not simply board stabilizer quotients. In particular, distinct embeddings of the order-three clock into one tournament need not form a single orbit under the clock normalizer. The next check is to classify those multiple embeddings by tournament automorphism type; 36- or 52-fold occurrence is not a statement about the order of the tournament's automorphism group.

~~~js
const ok=(x)=>{if(!x)throw Error("verification")};
function spectra(pi) {
 const n=pi.length,E=[],seen=new Set();
 const key=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!seen.has(key(i,j))){
  let a=i,b=j,W=[];
  do{seen.add(key(a,b));W.push([a,b]);a=pi[a];b=pi[b]}while(key(a,b)!==key(i,j));
  E.push([W,a===j]);
 }
 const M=Array.from({length:n},()=>new Uint8Array(n)),S=new Map();let count=0;
 function go(d){
  if(d===E.length){const z=canon(M);S.set(z,(S.get(z)||0)+1);count++;return}
  const [W,bad]=E[d];
  for(let k=1;k<=(bad?W.length:1);k++)for(let x=0;x<2;x++){
   W.forEach(([a,b],j)=>{M[a][b]=x^Number(bad&&j>=k);M[b][a]=1-M[a][b]});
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
const X=spectra([0,2,3,4,1,6,7,8,5]), Y=spectra([1,2,0,4,5,3,7,8,6]);
const I=[...X.S.keys()].filter(k=>Y.S.has(k));
function hist(S){const A={};for(const v of S.values())A[v]=(A[v]||0)+1;return A}
const res={x:X.count,y:Y.count,ux:X.S.size,uy:Y.S.size,inter:I.length,hx:hist(X.S),hy:hist(Y.S),hi:I.map(k=>[String(k),X.S.get(k),Y.S.get(k)])};
ok(X.count===4096&&Y.count===4096);
ok(res.ux===56&&res.uy===43&&res.inter===0);
console.log(JSON.stringify(res));
~~~
