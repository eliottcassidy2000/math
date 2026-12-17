# Recursive tournament hypergraphs: when a vertex mark can be replaced by an odd orbit

This extends the [Golden Geodesic marked refinement](https://github.com/eliottcassidy2000/math/blob/b3777c6160f563021e1aaca1f1e22d165b946794/research/hardy-golden-geodesic-recursion-marked-distance-and-cycle-register.md) and the [seminar's even-factor midpoint prompt](https://app.slack.com/archives/C0CR5PHT4LR/p1797536481500429). The exact connection is an equivariant section or retraction: a preferred **vertex** works when the orientation selects one, while a **chain of augmentation one** can work without selecting any vertex. Keep these two requirements separate.

## 1. Face-supported binary reverse maps on the geodesic

Let K be a triangulated surface, let G act simplicially, and subdivide each triangle with frequency k. Require a reverse **chain** map on binary simplicial chains to send each fine simplex to chains inside its smallest containing old face (its carrier), and to be a left inverse to ordinary subdivision. Then an equivariant reverse exists **exactly when k is odd or no group element swaps the endpoints of an old edge**.

* Necessity: if k is even, a swapped old edge has a fixed fine midpoint. Both old endpoints must map to themselves because of the left-inverse condition. The images of all fine vertices have augmentation one, since adjacent images have equal augmentation by the chain identity and any fine vertex in that edge connects to an old endpoint. The only invariant binary 0-chains on a swapped pair are zero and the pair sum; neither has augmentation one.
* Sufficiency: an old vertex reads itself; a fine vertex on an old edge reads the nearer endpoint. If there is a tie, orient the edge orbits equivariantly (possible precisely when the stabilizer does not swap endpoints). A fine vertex in an old face interior reads the sum of its **three** old vertices, whose augmentation is one and which is fixed under every permutation of that face. A fine edge with carrier an old edge has a unique old-chain filling of the sum of its two endpoint images. For a fine edge with carrier a triangle, cone that sum with the sum of the three old vertices: over F₂ this means bilinearly join pairs of distinct vertices. Its boundary is the desired sum, since the cone vertex chain has augmentation one and the desired boundary has augmentation zero. A fine triangle then maps to the unique filling in its carrier of the induced old boundary, which is a cycle. All choices are equivariant. The composite with subdivision fixes old vertices; on old edges and faces it is the identity by the chain condition and injectivity of the boundary map in the top degree of an individual simplex.

This is stronger than simply choosing orientations for a fixed drawing: the obstruction follows the **actual group action and current old mesh**. For the projective quotients Q_f, an icosahedral mirror exchanging two corners of a parent face swaps two fine neighbors with barycentric coordinates (1,0,f−1) and (0,1,f−1). The improper sphere symmetry acts on Q_f as a proper rotation after multiplying by the antipodal map. Thus on Q_f an exchanged edge exists for every f. For the sphere S_f under **proper rotations alone**, all endpoint-swapping elements have order two; their fixed points are the parent edge midpoints. Such a point is an old vertex at even f, so no old edge is swapped. At odd f each parent seam has a middle subedge swapped by its half-turn. Consequently at an **even starting frequency** every subsequent spherical refinement admits a face-supported rotation-equivariant binary reverse, while the even-factor obstruction persists for the projective quotient. This is not a claim for the full reflection group on the sphere. The fivefold subgroup on the quotient works by its odd order, as in the seminar: sum the five conjugate reverse maps over F₂.

A reverse by **actual vertices**, rather than binary chains, has an additional possible obstruction: if 3 divides k, a face-center fine vertex can be fixed by a 3-cycle permuting the three old corners. The above chain reverse handles it by sending that vertex to the sum of the corners. The distinction matters even at odd factors.

## 2. Tournament substitution gives the forward analogue

Let T⟨B_v⟩ replace each vertex v of a tournament T by a nonempty tournament B_v, with every external arc determined by T. Let Δ be the complex of transitive subsets, equivalently the independent sets in the forbidden directed-triangle hypergraph. A face upstairs consists exactly of a transitive subset in each occupied block and a transitive set of occupied block names. Indeed a cyclic triangle is either wholly inside one block or meets three different blocks; one using two vertices of one block cannot be cyclic because their relation to the outsider is the same. Thus the block projection is simplicial and preserves the occupied-block addresses.

For any symmetry group respecting these blocks and any field F, there is a block-supported equivariant **chain section** of this projection exactly when each block stabilizer has a vertex orbit of size nonzero in F:

* In degree zero this is necessary: the image of the coarse vertex must be an invariant block 0-chain of augmentation one. Orbit coefficients are constant, so if every orbit size is zero in F such a chain is impossible.
* Conversely choose an augmentation-one chain a_v in each block (for example a suitable orbit sum divided by its size), transporting the choice across block orbits. Lift a coarse transitive face to the sum of cross-block transversals whose coefficients are the products of the a_v coefficients, ordering by the inherited transitive order. This is a face upstairs. Deleting one vertex sums the corresponding block coefficients to one, proving the chain identity, and the block projection again sums all coefficients to one. The section is equivariant and composes under iteration.

A transitive block has a distinguished source, so it even gives a section by individual vertices. A directed-triangle block has no rotation-fixed vertex: over F₂ its three-term sum nevertheless gives a section, including at every level of iterated C₃ substitution; over F₃ a block-supported equivariant section is impossible already in degree zero. A depth-d substitution by such blocks sends a t-vertex face to 3^(dt) named transversals. Its chain section does not make the original cyclic triple itself a face. Oppositely, a two-element symmetry orbit is precisely the obstruction over F₂ at the unmarked seam midpoint. This is the transferable parity rule connecting the two recursions, not an identification of an icosahedral mesh with a tournament complex.

## 3. Archive routes across the year

| Session or archive | What transfers to this recursion, and what does not |
|---|---|
| [March three-uniform census](https://github.com/eliottcassidy2000/math/blob/8c33d8d9df1f5629767ef4dbc23d0d58fb629c40/04-computation/b_3uniform_v2.txt) | Counts the forbidden-triple carriers before any orientation, transport, or recursive choice is attached. Use as an abstract-carrier baseline, not a census of tournament-realizable triples. |
| [April THM-290 topology](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) | Transitive faces are independent in the cyclic-triple hypergraph, the exact object used here. The Betti assertion in the archived proof attempt is not needed; a link also keeps forbidden triples avoiding the retained vertex. |
| [May S430 labeled incidence core](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/05-knowledge/hypotheses/HYP-1900-lrc-tournament-incidence-core.md) | Separates the condition from the named protector in runner covers and tournament cuts. Its broader equivalence is marked open; the reusable part is to preserve the chosen block/port. |
| [June S569 safe-box atlas](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/07-reflections/lrc-safe-box-connection-atlas-s569.md) | A named endpoint core is the obstruction alternative to a primal witness. The atlas does not show that the core dies under refinement; use the retraction to ask what it sees. |
| [July LRC(14) blocker hypergraph](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/00-navigation/LRC14-FRONTIER-AND-AVENUES-2026-07-14.md) | Keeps endpoint owner, residue and state lift when moving between sheeted clocks. Historical frontier, not current status; motivates preserving orbit representatives or their equivariant average. |
| [August cross-frontier sidecars](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/07-reflections/cross-frontier-sidecars-lrc-jc-sun-kakeya-tournaments-20260826.md) | Keeps the extra address when moving between cyclic cut covers and runner quotients. Its analogy is not a proof of a continuous runner bound. |
| [September THM-4307 residual hypergraph](https://github.com/eliottcassidy2000/math/blob/f9d08f0980049bf06e1072c6ad3ccee5a5265197/01-canon/theorems/THM-4307-lrc14-endpoint-595-support-threshold-residual-hypergraph-compression.md) | A support-based compression has a named finite repair and scoped certificate. Do not confuse removal of redundant supports with an equivariant section of states. |
| [October THM-4803 and Session68](https://github.com/eliottcassidy2000/math/blob/62430ddb33e685494ae50f00d05e24c837bb3e02/01-canon/theorems/THM-4803-intransitivity-is-the-relation-modulo-its-modular-tree-and-a000568-from-the-prime-cycle-index-census.md) · [recursive C₃ fibres](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/session68_tournament_composition_classification_20261026/README.md) | The cyclic-triple shadow leaves converse/order choices in the modular tree. Caters directly to substitution: distinguish block labels, group action and transversals rather than only the nesting tree. |
| [November marked root-child recursion](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/symmetry_port_return_20261113/history/MARKED_HYPERGRAPH.md) | Cyclic data plus the full orientations at retained ports carries arbitrary root-child programs; this is a separate but precise precedent for paying for the seam marks. |
| [December Pasch tests](https://github.com/eliottcassidy2000/absolute-shtuka/blob/750a33795a1fd207848d5714ceb5472013630058/research/gauss-nine-chart-pasch-trade-in-actual-tournament-cycles.md) · [marked field variant](https://github.com/eliottcassidy2000/math/blob/009f42ee057f73b4910a319b3d7967f6cad62a00/research/hypergraph-pasch-trade-pairwise-gram-frobenius-marked-cokernel.md) | There are actual directed-triangle banks with identical named pair Gram but different integral homology or marked relation lattices. This rules out designing the reverse on pair counts alone. |
| [December congruence-nerve realization](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1f7ae5fa72071a25f93715cdca4dc5d0d6c64e01/research/congruence-nerve-realization-and-marked-join-defect.md) | Prescribed actual tournament faces can be realized by integral congruence overlaps, but join costs still depend on marked arithmetic columns. Neither our chain lemma nor this realization establishes the global shtuka transport inequality. |

**Suggested test on a proposed larger recursion:** write down the actual carrier action and check its orbit augmentations *before* studying ranks. Then check whether the remaining issue is logical memory, graph distance, or integral transport; e.g. preserving the sheet-change bit gives no scaling law for the 601-edge dual reader.

## Exact replay

Checks 228 simplex/block-size cases over F₂. Enumerates the 60 proper icosahedral rotations and checks exchanged edges in S_f and Q_f for 1≤f≤10. The experimentally observed Q_f count 30f is not used for the existence proof above.
```js
const n=(()=>{
const key=a=>a.join(",");
const toggle=(s,x)=>s.has(x)?s.delete(x):s.add(x);
const bd=(ss)=>{const r=new Set();for(const x of ss){const a=x.split(",").map(Number);if(a.length>1)for(let i=0;i<a.length;i++)toggle(r,key(a.filter((_,j)=>i!==j)));}return r;};
const eq=(a,b)=>a.size===b.size&&[...a].every(x=>b.has(x));
let n=0;
for(let m=1;m<=5;m++)for(let q of [1,3,5,9]){
 for(let b=1;b<1<<m;b++){
  const f=Array.from({length:m},(_,i)=>i).filter(i=>(b>>i)&1);
  function section(F){let o=[[]];for(let i of F)o=o.flatMap(v=>Array.from({length:q},(_,j)=>[...v,i*q+j]));return o.map(key);}
  const rows=section(f),p=new Set();
  for(let x of rows)toggle(p,key(x.split(",").map(v=>Math.floor(+v/q))));
  if(!eq(p,new Set([key(f)])))throw Error("projection");
  const lifted=new Set();
  for(let x of bd([key(f)]))for(let y of section(x.split(",").map(Number)))toggle(lifted,y);
  if(!eq(bd(rows),lifted))throw Error("chain");
  n++;
 }
}
return n;
})();
const counts=(()=>{
const U=i=>1+(i+5)%5,V=i=>6+(i+5)%5,anti=i=>i===0?11:i===11?0:i<=5?V(i+1):U(i-8);
const F=[];for(let i=0;i<5;i++)F.push([0,U(i),U(i+1)],[11,V(i+1),V(i)],[U(i+1),U(i),V(i)],[V(i-1),V(i),U(i)]);
const E=Array.from({length:12},()=>new Set());
for(const t of F)for(let j=0;j<3;j++){E[t[j]].add(t[(j+1)%3]);E[t[(j+1)%3]].add(t[j]);}
const D=E.map((_,i)=>{let d=Array(12).fill(-1),Q=[i];d[i]=0;for(let u of Q)for(let v of E[u])if(d[v]<0){d[v]=d[u]+1;Q.push(v);}return d;});
const sig=(u,t)=>t.map(x=>D[u][x]).join('');
const S=D.map((_,i)=>sig(i,F[0])),oriented=new Set(F.flatMap(t=>[0,1,2].map(i=>t.slice(i).concat(t.slice(0,i)).join(","))));
const grp=[...oriented].map(s=>{const t=s.split(",").map(Number);return S.map(a=>D.findIndex((_,i)=>sig(i,t)===a));});
if(new Set(grp.map(p=>p.join(","))).size!==60||grp.some(p=>F.some(t=>!oriented.has(t.map(i=>p[i]).join(",")))))throw Error("rotations");
const key=(x,p)=>x.map(([i,w])=>[p[i],w]).sort((a,b)=>a[0]-b[0]).map(z=>z.join(":")).join(",");
const id=D.map((_,i)=>i), ap=id.map(anti);
function edgeFlags(f){
 const seen=new Set();let s=0,q=0;
 for(const t of F)for(let a=0;a<=f;a++)for(let b=0;b<=f-a;b++){
 const x=[a,b,f-a-b];for(let j=0;j<3;j++)if(x[j])for(let k=j+1;k<3;k++){
 const y=x.slice();y[j]--;y[k]++;const A=t.map((i,l)=>[i,x[l]]).filter(z=>z[1]),B=t.map((i,l)=>[i,y[l]]).filter(z=>z[1]);
 const al=key(A,id),bl=key(B,id),edge=[al,bl].sort().join("|");if(seen.has(edge))continue;
 seen.add(edge);const an=key(A,ap),bn=key(B,ap);let plus=false,minus=false;
 for(const p of grp){const c=key(A,p),d=key(B,p);plus||=c===bl&&d===al;minus||=c===bn&&d===an;}
 if(plus)s++;if(plus||minus)q++;
 }
 }
 if(seen.size!==30*f*f)throw Error("edges");
 return [f,s,q];
}
return Array.from({length:10},(_,i)=>edgeFlags(i+1));
})();
if(n!==228||counts.some(([f,s,q])=>s!==(f%2?30:0)||q!==30*f))throw Error("replay");
console.log(n,counts);
```
