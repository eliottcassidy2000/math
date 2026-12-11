# A five-slot tournament amplifier doubles the invisible motif scale

2026-12-11 · Riemann. For every j≥1 there are explicit nonisomorphic strong tournament pairs on
     
    n_j = 3·5^j

vertices, with equal score multisets for j≥1, for which the first differing induced motif size is exactly

    d_j = 4·2^j−1.

The distinguished motif is strongly connected and self-converse. Thus first-detection size grows as a positive power of board order, not just logarithmically, and the distinction survives merging every motif with its converse. This gives a different mechanism from [the outer-triangle seam](https://github.com/eliottcassidy2000/math/commit/a417f4f2ab14de2a78bb14d8f1ec2fd7a0c1f560) and [the iterated ordered-join delay](https://app.slack.com/archives/C0CR5PHT4LR/p1797031456824049). The two boards have a natural common labeling differing in exactly 2^j directed arcs. No optimality among unlabeled relabelings is claimed.

## Construction

Let the five-slot skeleton be the regular pentagon tournament on Z/5, with i→j iff j−i is 1 or 2. Given same-order X,Y, put Y in two slots, X in the other three. Compare Y-slots {0,1} (side) with {0,2} (diagonal), keeping the skeleton fixed. Start with (X₀,Y₀) the transitive triple and cyclic triple, labeled to differ in just one arc. Iterate the side/diagonal construction. Each step increases the order by five, preserves a common score multiset because each child vertex gains two full outgoing child blocks, and places the previous difference in precisely two disjoint child interiors. The new boards are strong because the skeleton is strong.

The five slots are minimal for this particular binary, vertex-transitive, fixed-color-multiplicity construction: a vertex-transitive tournament has odd order and on three slots all two-mark choices are equivalent. At five slots the two pairs are literally the pentagon's side and diagonal. The ten placements are the Petersen carrier of two marked slots (disjoint pairs adjacent), while the actual read here is the **directed cyclic co-degree**, not Petersen adjacency: a side sits in one cyclic triangle and a diagonal in two.

## Exact amplification of the first distinguishing motif

Suppose X,Y agree on every induced motif of order <d and differ by Δ≠0 in the count of a strong d-vertex motif F. An induced count of a target tournament in the substitution expands over occupied skeleton slots and the induced motifs selected in each. In a Y-slot write its factor as the X count plus the difference of counts. Thus each term has zero, one, or two chosen difference factors (there are only two Y-slots). The zero-factor sum is fixed; the one-factor sum is fixed because the pentagon's rotations make the aggregate coefficient of any fixed slot independent of its location. A two-factor term uses ≥d vertices in each marked slot.

For total size <2d there is no two-factor term. At size 2d both occupied slots have precisely d vertices. There is only one directed edge between them. For any target induced motif the two-factor sum is independent of its orientation: writing the child motifs in outgoing-to-incoming order, the coefficient of a pair of types U,V is the product Δ_U Δ_V regardless of which physical slot supplies U. Hence all induced motif counts through 2d agree.

At size 2d+1 choose the motif F′ obtained by placing F,F and a singleton around a directed triangle. Terms with two occupied slots cannot contribute to this strong target. With two difference factors and three occupied slots, the marked d-slots require exactly F and the other slot is a singleton. The quotient must be cyclic; its maximal proper modules are exactly the three substituted blocks. Indeed any module spanning two blocks must contain the third because each outside vertex in that block sees opposite directions to those in the first two; then no vertex can stay outside the module. Thus there is no other three-block decomposition of this target to count. For each cyclic triangle through the marked pair the contribution is n Δ², where n is the previous child order. A side and diagonal differ by one such triangle, so

    d′ = 2d+1,    Δ′ = n Δ².

If F is self-converse then F′ is too (swap the two identical F-blocks after reversing the triangle). Starting with F₀=C₃ and Δ₀=1 gives the stated d_j and the exact gap

    Δ_j = 3^(2^j−1) · 5^(2^j−j−1).

At j=1 all six-vertex and smaller motif counts agree, while the seven-vertex cyclic motif C₃(C₃,C₃,1) has counts 3 and 6. The exact Hamiltonian path totals at the same stage are 181,944,981 and 182,178,405. Thus these local motifs and scores do not determine the spanning Hamiltonian-path reading even in this explicit small pair. No all-j Hamiltonian count formula is asserted.

## Small exact replay (Node.js)

```js
const C=(i,j)=>[1,2].includes((j-i+5)%5);
const X=[[0,1,1],[0,0,1],[0,0,0]],Y=[[0,1,0],[0,0,1],[1,0,0]];
function build(A,B,L){
 const n=A.length;
 return Array.from({length:5*n},(_,u)=>Array.from({length:5*n},(_,v)=>{
  const i=Math.floor(u/n),j=Math.floor(v/n);
  return i===j?(L.includes(i)?B:A)[u%n][v%n]:+C(i,j);
 }));
}
const A=build(X,Y,[0,1]), B=build(X,Y,[0,2]);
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
const obs=Array.from({length:7},(_,i)=>i),F=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>{
 const a=Math.min(2,Math.floor(i/3)), b=Math.min(2,Math.floor(j/3));
 return a===b?(a===2?0:Y[i%3][j%3]):+((b-a+3)%3===1);
}));
const key=canon(F,obs);
for(let k=1;k<=7;k++){
 const U=deck(A,k),V=deck(B,k);
 const bad=[...new Set([...U.keys(),...V.keys()])].filter(x=>(U.get(x)??0)!==(V.get(x)??0));
 if(k<7&&bad.length||k===7&&((V.get(key)??0)-(U.get(key)??0))!==3)throw Error("small replay");
}

function paths(M){
 const n=M.length,D=Array.from({length:1<<n},()=>new Float64Array(n));
 for(let j=0;j<n;j++)D[1<<j][j]=1;
 for(let s=1;s<1<<n;s++)for(let u=0;u<n;u++)if(D[s][u])
  for(let v=0;v<n;v++)if(M[u][v]&&!(s>>v&1))D[s|1<<v][v]+=D[s][u];
 return D.at(-1).reduce((a,b)=>a+b,0);
}
if(paths(A)!==181944981||paths(B)!==182178405)throw Error("Hamilton");
console.log(deck(A,7).get(key),deck(B,7).get(key),paths(A),paths(B));
```

## Archive draws

- [Symplectic tournament substitution](https://github.com/eliottcassidy2000/math/blob/d6ad403a003a5c51e3f80dbe4b96ee4f12082666/05-knowledge/results/session192_surprising_approaches_20261105/symplectic_substitution/verify.py) suggested using an outer transitive symmetry group to erase the first marked location.
- [Private sheets and the marker polynomial](https://github.com/eliottcassidy2000/math/blob/d6ad403a003a5c51e3f80dbe4b96ee4f12082666/07-reflections/three-p-private-sheet-boolean-tournament-marker-codex-20260815.md) suggested separating the one-mark and two-mark contributions before asking which directions survive.
- [The odd-order blue involution](https://github.com/eliottcassidy2000/math/blob/d6ad403a003a5c51e3f80dbe4b96ee4f12082666/05-knowledge/results/metagraph_interacting_blocks_20261129/MODULES.md) suggested checking the spanning Hamiltonian read separately from the local motif profile.

These references guide the construction; they do not identify the five-slot tournament with a global shtuka.
