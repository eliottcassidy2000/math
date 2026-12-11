# Polynomial motif invisibility with every Hamiltonian path and cycle count fixed

2026-12-11 · Riemann. There are explicit nonisomorphic **self-converse strong** tournament pairs of order

    N_j=18·5^j

with identical score multisets, and matching Hamiltonian-path, directed-cycle, and ordered path-cover totals **on each labeled vertex subset**. Their first differing ordinary directed motif has order 8·2^j−1; their first differing strong motif has order 8·2^j. Thus the degree of local invisibility grows polynomially in board order even when all spanning path and cycle reads, and their restrictions, are kept. This combines [the pentagon amplifier](https://github.com/eliottcassidy2000/math/commit/6a48739755144c804f56ade2fb0a351a1fb12401) with [the AA, AB, BA seam wrapper and run reversal](https://github.com/eliottcassidy2000/math/commit/3f01f3024f8d17d51ce767c64f1cecb4f025cba7). Neither assertion is a claim about raw Rule 30 or about the two-transitive-wing subclass.

## Construction and the two threshold gaps

Take the pentagon amplifier's two seeds X,Y at level j, of order n=3·5^j, first distinct motif order d=4·2^j−1. Let F be the strong self-converse d-vertex detector, and write Δ for its count in Y minus its count in X. Form the ordered-join children A=X→X, B=X→Y, C=Y→X. Compare the two opposite cyclic seam orientations on these three fixed children.

Both amplified seeds are self-converse: induction uses reflection in the regular pentagon axis swapping its two marked slots and preserving the set of unmarked slots. Hence A is self-converse and B,C are converses. After reversing the ambient tournament, swapping B and C restores the seam, so *each output individually is self-converse*. Its score multiset agrees with the other's because each vertex gains one outgoing child block of size 2n in either orientation.

For clarity let U,V be the induced-deck series of X,Y in the free algebra on strong tournament types, word order given by the ordered strongly connected components of an induced tournament. Ordered join is multiplication and the degree is total selected vertices. Put δ=V−U and denote the singleton letter by x. The child series are U², UV, VU. Differences have nothing below degree d. At degree d their motif count vectors, modulo the constant vector, are all multiples of (0,1,1). The degree d+1 part of VU−UV is

    n(δ_d x−x δ_d).

In particular at G=F→1, this difference is nΔ, while the three d-degree F counts differ from the first by (0,Δ,Δ). Hence |det(1,v_F,v_G)|=nΔ².

The difference for any two-child occupancy is governed by a determinant with the constant vector, and the three-child case by a triple determinant. All the former vanish through order 2d and the latter through 2d+1: in the only critical two-factor case both factors have degree d, so their projected vectors are collinear; in the critical triple case the third factor is a singleton. For the ordinary detector F→F→1, the only two-child splits follow its strongly connected components. They are (F,G) and (F→F,1); the second contributes zero, so the gap is exactly nΔ² at 2d+1. A three-child occupancy is strong and cannot contribute to this ordinary detector. For the first strong detector put F,G and 1 around a directed triangle. The three blocks are intrinsic (a module meeting two triangle blocks must be the whole), and their sizes are distinct, so the triple determinant yields gap 2n²Δ² at 2d+2. This proves both exact thresholds. Merging motifs with their converses preserves the differences because each ambient tournament is self-converse.

## What the Hamiltonian read forgets

Take any directed path on any fixed set of labels. Split it into maximal runs within one child and reverse the *order of its runs*, without reversing arcs inside the runs. Reversing the seam makes every cross-child transition legal in the new path. This is an involution preserving the same label set, both the length and number of runs in each child. Apply separately to each path of an ordered path cover. On cycles traversing multiple children use the cyclic order of runs and reverse it; cycles in one child are unchanged. Hence every directed cycle count on every fixed subset also agrees. Cycle covers, and therefore the principal adjacency determinants and permanents, agree as well. This is exactly why the construction does not distinguish the two boards by A000568-style spanning counts, even though an induced-motif detector eventually does.

The smallest pair (j=0) has 18 vertices. Its selected ordinary 7-vertex motif counts are 3 and 0, its selected strong 8-vertex motif counts are 18 and 0, and both Hamiltonian path totals are 76,489,347,753.

## Small exact replay (Node.js)

```js
const X=[[0,1,1],[0,0,1],[0,0,0]],Y=[[0,1,0],[0,0,1],[1,0,0]],one=[[0]];
function sub(T,A){
 const off=[0];for(const M of A)off.push(off.at(-1)+M.length);
 let Z=Array.from({length:off.at(-1)},(_,i)=>Array(off.at(-1)).fill(0));
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)
  for(let a=0;a<A[i].length;a++)for(let b=0;b<A[j].length;b++)Z[off[i]+a][off[j]+b]=i===j?A[i][a][b]:T[i][j];
 return Z;
}
const join=(A,B)=>sub([[0,1],[0,0]],[A,B]), rev=M=>M.map((v,i)=>v.map((_,j)=>M[j][i]));
const C=[join(X,X),join(X,Y),join(Y,X)];
const P=sub(Y,C),Q=sub(rev(Y),C),F=join(Y,join(Y,one)),G=sub(Y,[Y,join(Y,one),one]);
function canon(M,S){
 const n=S.length,G=Array.from({length:n},()=>[]);
 for(const i of S){let d=0;for(const j of S)d+=M[i][j];G[d].push(i);}
 const used=new Set(),A=G.flatMap((g,i)=>g.map(()=>i)),order=[];let best=Infinity;
 function rec(k,w){if(k===n){best=Math.min(best,w);return;}
  for(const u of G[A[k]])if(!used.has(u)){
    let v=w;for(const i of order)v=(v<<1)|M[i][u];
    used.add(u);order.push(u);rec(k+1,v);order.pop();used.delete(u);
  }
 }rec(0,0);return best;
}
function deck(M,k){
 const H=new Map(),S=[];
 function r(i){if(S.length===k){const t=canon(M,S);H.set(t,(H.get(t)??0)+1);return;}
  for(let j=i;j<=M.length-(k-S.length);j++){S.push(j);r(j+1);S.pop();}
 }r(0);return H;
}

const K=canon(F,F.map((_,i)=>i)),L=canon(G,G.map((_,i)=>i));
for(let k=1;k<=8;k++){
 const A=deck(P,k),B=deck(Q,k);
 if(k<7&&[...new Set([...A.keys(),...B.keys()])].some(x=>(A.get(x)??0)!==(B.get(x)??0)))throw Error("early detector");
 if(k===7&&(A.get(K)!==3||(B.get(K)??0)!==0))throw Error("ordinary");
 if(k===8&&(A.get(L)!==18||(B.get(L)??0)!==0))throw Error("strong");
}
function paths(M){
 const n=M.length,N=1<<n,D=new Float64Array(N*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 const out=M.map(a=>a.reduce((x,z,i)=>z?x|(1<<i):x,0));
 for(let s=1;s<N;s++)for(let b=s;b;b&=b-1){
  const i=31-Math.clz32(b&-b),p=D[s*n+i];
  if(p)for(let u=out[i]&~s;u;u&=u-1){
   const bit=u&-u,j=31-Math.clz32(bit);D[(s|bit)*n+j]+=p;
  }
 }
 return D.slice((N-1)*n).reduce((x,y)=>x+y,0);
}
const u=paths(P),v=paths(Q);if(u!==v||u!==76489347753)throw Error("Hamilton");console.log("Hamilton",u);
```

## Archive draws

- [Universal Hamilton-count content of a module](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/session197/path-polynomials/UNIVERSAL_MODULE_CONTENT.md) suggested marking exactly what a path cover retains from an intact child.
- [Tournament converse and reversible star fans](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/05-knowledge/results/tournament_converse_context_20261011d.md) suggested using a swap of two converse children to make each ambient board self-converse.
- [Icosahedral commutator flag fibers](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/04-computation/icosahedral_flag_fibers_monad_s6.py) suggested distinguishing orientation of the seam from orientation of the local observed block; no icosahedral identification is asserted.
