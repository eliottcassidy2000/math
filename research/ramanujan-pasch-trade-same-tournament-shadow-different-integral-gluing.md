# A Pasch trade invisible to the tournament shadow changes integral gluing

**Answer to the source question so far.** Alpöge's [announcement](https://x.com/__alpoge__/status/2130080183470411888) points to a definition but does not state it. The [completed Sutherland audit](https://math.mit.edu/~drew/alpoge-anon-claude/) verifies the published Lean statements; no absolute-shtuka definition appears as a target in its list. The [released-source audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/notes/mit-release-source-trace-abc-roth-zilber-pink.md) does identify a local Witt/Fontaine-theta interface, and the [decoded measured lattice](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/notes/decoded-base-change-frobenius-completion.md) identifies coefficient base change and same-prime Frobenius. Neither identifies the actual global definition or a comparison across primes. In [Scholze's survey, §§9–10](https://www.math.uni-bonn.de/people/scholze/Rio.pdf#page=21), the ordinary Hodge(-Tate) diagonal and Frobenius-twisted de Rham diagonal are distinct, and the compatibility across p is an additional question. The finite test below is not that geometry.

## Recover two precise old mechanisms

- July [THM-2305](https://github.com/eliottcassidy2000/math/blob/85a30e68a5fa7f5f91990ac1d2e05de1492ff5bf/01-canon/theorems/THM-2305-canonical-blocker-word-handoff-hypergraph.md) distinguishes a true simultaneous blocker fork from two separate owner edges. Its directed cycles need not compose: the necessary incoming/outgoing set intersection is not recorded by the edge relation.
- October [THM-4803](https://github.com/eliottcassidy2000/math/blob/62430ddb33e685494ae50f00d05e24c837bb3e02/01-canon/theorems/THM-4803-intransitivity-is-the-relation-modulo-its-modular-tree-and-a000568-from-the-prime-cycle-index-census.md) concerns a different direction: the actual cyclic-triple relation of a tournament fixes its modular tree and leaves prime-node reversals and linear-node permutations; compare [the primary realization paper](https://arxiv.org/abs/1805.04607). It does not say a 2-shadow of an arbitrary face complex recovers its 3-incidence.

The [linked elliptic-net proof guide](https://github.com/kzoacn/math/blob/main/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/proof-guide.md) makes the analogous distinction explicit in another carrier: working node by node after common lifting and dividing after interpolation is not equivalent to dividing local coefficients before assembling the comparison. The repository distinguishes the formal verification of its earlier machine from the conditional components supporting the sharper constant in the new preprint. This is an analogy for order of comparison, not a link between its theorem and an absolute shtuka.

## Same marked pair contractions, different integral holonomy

On vertices 1 to 7 put these eleven faces in both complexes:
     
    245 167 134 156 136 347 357 235 467 237 127.
     
In the first add 123,145,246,356; in the second add 124,135,236,456. This Pasch trade preserves every pair co-degree, by direct expansion, and so also every vertex degree. Every pair has positive co-degree in both. In particular the labelled vertex–face incidence matrices I_1,I_2 have the same contraction I_i I_iᵀ, and the complete oriented 1-skeleton can be the exact same marked tournament in both. If faces are viewed as a symmetric three-index indicator tensor, its two-index marginals are identical. The exact 3-tensor is not identical.

For each complex cancel the six-edge spanning star at vertex 1. A basis for the integral cycle lattice of the complete 1-skeleton is [1,i]+[i,j]−[1,j] for 2≤i<j≤7. Each face boundary in that basis is obtained just by dropping its star entries, so the 15 remaining edge rows and 15 faces give a square matrix. With the replay's row/column order their determinants are +1 and −2. Thus the integral H₁ groups are **0** and **Z/2**; the rational ranks and the entire pair contraction still agree. Both cases have a literal open-star cover whose intersections occur exactly when the corresponding face is present.

This has an explicit descent interpretation. Place a copy of the rank-one integral lattice at each vertex, allow transitions ±1, impose the face cocycle equation, and quotient by vertex changes of sign. A spanning-star gauge sets all star signs to +1. The first incidence system admits only the trivial gauge class; the second admits one more class, putting minus signs on 23,25,26,37,45,46,47,57 and plus signs elsewhere. Every selected triangle has sign product +1. This additional class is invisible if one retains the edge ranks, pair co-degrees, rational homology, or reduces the transition units from Z to F₂. For the latter the unit −1 becomes +1, even though the underlying complex has nontrivial F₂ first cohomology.

The examples are arbitrary hypergraph face selections over a common tournament skeleton, **not** claimed as cyclic triples of tournaments. For instance both contain three faces on vertices 1,3,5,6; four-vertex tournaments have at most two directed triangles. A stringent next test is to repeat the equal-pair-contraction search inside realizable C3 structures, and separately require a coefficient/Frobenius comparison on the actual overlap rings in the arithmetic model. The example only rules out replacing that data by a 2-shadow.

## Replay

```js
const common=[[2,4,5],[1,6,7],[1,3,4],[1,5,6],[1,3,6],[3,4,7],[3,5,7],[2,3,5],[4,6,7],[2,3,7],[1,2,7]];
const trades=[[[1,2,3],[1,4,5],[2,4,6],[3,5,6]],[[1,2,4],[1,3,5],[2,3,6],[4,5,6]]];
const T=trades.map(v=>v.concat(common));
const E=[];for(let i=1;i<=7;i++)for(let j=i+1;j<=7;j++)E.push([i,j]);
const counts=t=>E.map(e=>t.filter(f=>e.every(x=>f.includes(x))).length);
if(counts(T[0]).join()!==counts(T[1]).join()||counts(T[0]).includes(0))throw Error("shadow");
function det(t){
 const M=E.filter(([a])=>a>1).map(([a,b])=>t.map(([i,j,k])=>(a===j&&b===k?1:0)-(a===i&&b===k?1:0)+(a===i&&b===j?1:0)));
 let u=1,sign=1;
 for(let k=0;k<14;k++){
  let i=k;while(i<15&&!M[i][k])i++;if(i===15)return 0;
  if(i!==k){[M[i],M[k]]=[M[k],M[i]];sign=-sign;}
  const v=M[k][k];
  for(let i=k+1;i<15;i++)for(let j=k+1;j<15;j++){
    const x=(M[i][j]*v-M[i][k]*M[k][j])/u;
    if(!Number.isSafeInteger(x))throw Error("exact division");M[i][j]=x;
  }
  u=v;
 }
 return sign*M[14][14];
}
if(T.map(det).join()!=="1,-2")throw Error("det");
const minus=new Set(["23","25","26","37","45","46","47","57"]);
if(T[1].some(([a,b,c])=>[a+""+b,a+""+c,b+""+c].filter(x=>minus.has(x)).length%2))throw Error("cocycle");
```
