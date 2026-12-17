# The archived Neményi pentagon: marked coherence, braid transport, and what endpoint contraction deletes

This is an archive-first crosswalk for “Braided Glyphic Algebra” and “Arithmetic Tensor Geometry,” not an interpretation of a circulated diagram or a claim that the archive uses those exact names. The shared operation is **compose with the actual named interface, then take the readout**. Rebracketing a fixed word, braiding a word with a transported factorization, and erasing an intermediate state are three distinct operations.

## The earlier sessions and the exact point they meet

| Archived session | What it actually supplies |
|---|---|
| [September Collatz carry and coherence](https://github.com/eliottcassidy2000/math/blob/ac86bdecd35c94c22f638b88865f66b401d3c8c9/05-knowledge/results/collatz_pentagon_operator_coherence_20260930.md) | The carry must be composed with both endpoint scalings; recording only input/output residue names loses it. |
| [November fixed isothermal net](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/session285_five_web_20261112/stress/PROOF.md) | For regular fixed net h and the stated equilibrium/harmonic-trace assumptions, the local stress space has four real amplitude coordinates in a Hermitian 2×2 form and a free pressure anchor. This is the classical five-constant mechanism, distinct from five graph vertices; cf. [Neményi 1933](https://doi.org/10.1002/zamm.19330130506) and [Sáenz](https://link.springer.com/article/10.1007/s00707-008-0118-3). |
| [December 8 marked tournament associator](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md) | The five bracketings of four flip spans straighten to a single record of four labeled moves and three actual comparison isomorphisms. Coarse quotienting drops these isomorphisms even if it preserves associativity of counts. |
| [December 9 Neményi conductor pentagon](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) | One actual Airy stress gives two different marked sample transports: the pressure line uses companion A(2), the angular deviator A(2cos θ). Preserve adjacent sample pairs and every Mac Lane bracket keeps the same interface tuple. This is not an equivalence of the continuous directions. |
| [December 10 Frobenius correspondence braid](https://github.com/eliottcassidy2000/math/blob/2c809abddb4c9b67be3d4dfb35e523f560596c74/05-knowledge/results/fermat_absolute_shtuka_braided_frobenius_correspondences_20261210.md) and [December 12 registered matrix tilings](https://github.com/eliottcassidy2000/math/blob/14b21c56668a8634c0f75894d3ce9a3d0d0fda2a/05-knowledge/results/hardy_overlapping_tilings_perpendicular_seams_20261212.md) | A Hurwitz braid can alter factors with the same endpoint operator; in tensor contraction the named middle ports give APB for relative registration P. Both are marked composition laws, not interchangeable notions of equivalence. |
| [December 15 endpoint Smith calculation](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/research/nemenyi-mac-lane-prime-power-endpoint-smith_20261215.md) and [global Airy period](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/research/gauss-nemenyi-mac-lane-global-airy-skew-period.md) | Two distinct failures after dropping data: at five steps of a 25-fold sample the glued endpoint cokernel is Z/25⊕Z/5, versus (Z/5)³ after branch separation. In the real stress chart, a pressure test can close even when the Airy potential still has a nonzero affine period. Equal small readouts therefore do not imply descent. |

For the broader braid/tensor source trail see the [earlier eighteen-note concordance](https://github.com/eliottcassidy2000/math/blob/9e80479a63eb1125f6281ed376091a21845a35f1/research/braid-transport-arithmetic-tensor-geometry-archive-concordance.md). The result below uses the archived arithmetic sample law, not a new assertion about physical elastic boundaries.

## A tournament test for endpoint contraction: the characteristic-three rotation forest

Use the [prime-power Neményi sample rule](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/research/nemenyi-mac-lane-prime-power-closed-pentagon.md). At p=3, the Dirichlet eliminator of an interval of length L is a unit exactly when L is nonzero mod 3. Divide a full return into k positive consecutive blocks of total length divisible by 3. Call an ordered binary bracketing *regular* if every proper block of that bracketing (including leaves) can be eliminated; do not demand elimination at the final full return. This keeps the ordered word fixed. If any leaf is already zero mod 3, there are no regular trees.

**Theorem.** The graph of regular trees under single associativity rotations is a disjoint union of paths. In any component every move is at the root. More precisely, forget the root and suppress its degree-two vertex, retaining the cyclic leaf order of the unrooted plane binary tree. A component consists exactly of inserting the root on the edges along the path from the first to the last leaf of that tree.

**Proof.** A rotation compares ((A B) C) and (A (B C)). Put a,b,c for the three block residues. At a non-root rotation, both regular trees would require a,b,c,a+b,b+c,a+b+c to be nonzero. The first two sums force a=b=c in F₃, making the last sum zero. Thus every allowed move is at the root. Forgetting the root of degree two sends either such move to the same unrooted tree: it merely slides the insertion edge across a trivalent vertex. Every edge of the unrooted tree is a cut with a nonzero residue on each side, since one side is a proper bracketed block in the original rooting and the full residue is zero. This property is independent of rooting. The permitted root edges for the specified linear leaf order are precisely those separating its first and last leaves; cutting any of those produces the same list beginning at that boundary gap. Consequently every such rooting is regular and consecutive edges along that path are related by one legal root rotation. This proves the classification. In particular no pentagon, or any cycle, survives in this compressed rotation graph. ∎

**Literal tournament encoding.** Form vertices for the k+1 cumulative boundary positions, labeled by their residues in F₃, with the first and last both zero. Orient cross-residue arcs 0→1→2→0, with arbitrary arcs inside each residue block. Bracketings are triangulations of the boundary polygon with the first–last side distinguished. A proper interval edge may be used exactly when its endpoints have different residue. Therefore a regular bracketing is equivalently a triangulation whose non-root triangles are **actual directed cycles**, while the root triangle has the repeated zero residue and is transitive. The converse holds because any internal interval edge is incident to a non-root triangle. This uses the named cyclic-triple hypergraph of this tournament; it is not the transitive-face complex and not an assertion that a five-cycle in the tournament is Mac Lane's pentagon.

**Finite example.** For six consecutive block lengths (1,1,1,1,1,4) at the nine-step sample, all leaves have residue 1. There are six regular bracketings in two components of sizes **2 and 4**; separated endpoint charts cannot walk between them by any regular rotation. Retaining adjacent marked states instead restores the full coherence graph, which is not disconnected. At p≥5 a non-root move can already survive with a=b=c=1. The 3→5 contrast is therefore a real cutoff for these compressed flips, not a change in the coherence identity.

This gives an archive-backed stress test for the two proposed unifying directions: the braid needs marked transport, the arithmetic tensor needs the same registered interface, and even a coherent integral object can project onto a disconnected graph of endpoint charts.

### The same disconnected example exists at every odd prime

Regularity depends only on **equality of cumulative residues**, not on their numeric values separately. Thus relabel any used residue set by an injective map into another residue field, carrying the base residue to zero; take each new block residue to be the difference of successive labels. This preserves the entire regular flip graph. Positive representatives of the differences can be chosen and the final length raised to a sufficiently large power of the new prime by adding a multiple of that prime to one block. In particular at p=5, the 25-step sample (18,1,1,3,1,1) has cumulative residues 0,3,4,0,3,4,0 and exactly the same two path components of sizes 2 and 4. This is an embedded three-residue obstruction. It says nothing about whether disconnected examples persist when every available phase is required to occur.

## Replay
```js
const out=(()=>{
const trees=n=>n===1?[0]:Array.from({length:n-1},(_,i)=>trees(i+1).flatMap(a=>trees(n-i-1).map(b=>[a,b]))).flat();
const key=t=>JSON.stringify(t);
function rot(t,rootOnly){
 if(!Array.isArray(t))return [];
 const [l,r]=t,O=[];
 if(Array.isArray(l))O.push([l[0],[l[1],r]]);
 if(Array.isArray(r))O.push([[l,r[0]],r[1]]);
 if(!rootOnly)O.push(...rot(l,false).map(x=>[x,r]),...rot(r,false).map(x=>[l,x]));
 return O;
}
function cert(t,w){
 let i=0,valid=true;
 function walk(x,root){if(!Array.isArray(x))return w[i++];const d=walk(x[0],false)+walk(x[1],false);if(!root&&d%3===0)valid=false;return d;}
 walk(t,true);return valid;
}
let cases=0, forests=0,witness=[];
for(let n=3;n<=8;n++){
 const all=trees(n);for(let m=0;m<1<<n;m++){
  const w=Array.from({length:n},(_,i)=>m>>i&1?1:-1);if(w.reduce((a,b)=>a+b,0)%3)continue;
  const verts=all.filter(t=>cert(t,w)), keys=new Set(verts.map(key));
  const used=new Set(),sizes=[];
  for(const q of verts){
   const a=key(q);if(used.has(a))continue;
   used.add(a);let edges=0;const L=[q];
   for(let j=0;j<L.length;j++){
    const s=L[j], good=rot(s,false).filter(t=>keys.has(key(t)),),root=rot(s,true).filter(t=>keys.has(key(t)));
    if(good.length!==root.length||good.length>2)throw Error("bad rotation");
    edges+=good.length;
    for(const x of good){const b=key(x);if(!used.has(b)){used.add(b);L.push(x);}}
   }
   if(edges!==2*(L.length-1))throw Error("not a path");
   forests++;sizes.push(L.length);
  }
  if(!w.some(x=>x===1))witness.push([n,sizes.sort((a,b)=>a-b)]);
  cases++;
 }
}
return {cases,forests,witness};
})();
if(out.cases!==168||out.forests!==392||out.witness[1][1].join()!=="2,4")throw Error("certificate");
console.log(out);
```
