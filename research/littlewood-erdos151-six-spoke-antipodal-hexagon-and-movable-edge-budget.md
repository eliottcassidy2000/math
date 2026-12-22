# Erdős 151 receiver switches are antipodal hexagons, with an exact movable-edge bank

2026-12-22. This is the next refinement of [the fresh-receiver cycle-rank and full-word decoder](https://github.com/eliottcassidy2000/math/blob/b9124b3e7b97f3dea2a0e16cb7efba528b651330/research/littlewood-erdos151-fresh-receiver-cycle-rank-and-six-spoke-decoder.md). In the degree-nine isolated-high-triangle branch, the balanced four-port exchange transfers to either 248 singleton full star signs or 24 two-lift signs. The two lifts differ on six sites; their exact geometry below is stronger than the Hamming distance.

## 1. General switch interval lemma

Suppose x and y are legal assignments for a graph of frozen binary clauses x_u=x_v=c_uv forbidden. Let S be the coordinates on which x and y differ. Every edge inside S joins opposite colors in x: otherwise in one of x,y its ends would both equal the frozen color. Orient such an edge u->v if changing u alone from x to y violates the clause (equivalently, the frozen color is x_v). Partial changes of x on a subset U of S are legal exactly when U is successor-closed in this orientation. Edges outside S or between S and its complement cannot obstruct a partial switch, since both endpoint assignments are legal. This gives a bijection between assignments in the coordinate interval [x,y] and upsets of the condensation DAG of the oriented graph on S. In particular the interval has exactly two words iff the oriented graph on S is strongly connected. This elementary argument is valid at all orders.

## 2. The six-site switch is a geometric hexagon

For the 24 two-word receiver signs from the preceding atlas, all are covered by the following three exact marked geometries. The six switched sites have a Hamiltonian C6. The two fixed sites are both ports and each has exactly two neighbors on the C6, forming an antipodal pair. The other two ports are themselves an antipodal pair on the C6. Thus, after rotation, the port directions can be read on the three antipodal diameter labels.

- Four signs: both fixed ports attach to the SAME antipodal pair, and the switch graph is exactly C6.
- Eight signs: the two fixed ports attach to DIFFERENT antipodal pairs, and the switch graph is exactly C6.
- Twelve signs: both fixed ports attach to the SAME antipodal pair, and the switch graph is C6 plus the remaining antipodal chord, distinct from the two marked directions.

The orientation from the switch lemma is a directed C6 in 20 cases, eight of which have the extra chord; in the other four cases there are two directed C4's sharing the chord. In the latter case the hexagon is not directed; two directed three-edge paths run in parallel and the chord closes both. Both structures are strongly connected and have just two switch-interval words. The twin-ear no-chord geometry is also Shannon's four-path (2,2,3,3) hostile core with two fixed port interiors and switched antipodal endpoints. The chorded and split-ear variants retain the actual distinct attachment bearings.

## 3. Exact one-edge freedom budget

Let an edge of the reduced receiver link be movable if, after fixing all its other frozen colors, the edge color may be chosen freely. This is a constrained local conditional statement: an edge can be used this way only if the surrounding physical host permits the recoloring.

For each signed receiver in the preceding balanced-four-port singleton or exchange case, remove each frozen link constraint separately. Compute the new projected bank. The removed edge unlocks the source iff that bank is not contained in the original forbidden B. Reinsert its color uniquely when its endpoint spokes are equal, arbitrarily otherwise.

- For the 248 singleton-B signs, the histogram of numbers of good movable edges is 8:32, 9:144, 10:56, 11:16. Thus at least eight named edges unlock every such source.
- For the 248 singleton receiver signs facing a two-word exchange B, there are four eligible forbidden B's containing the singleton, so 992 sign/set tests. The histogram is 8:128, 9:576, 10:224, 11:64. Again at least eight edges unlock each actual B.
- For the 24 true two-lift exchange signs, all ten edges of the unchorded geometry unlock (12 cases), all eleven of the chorded double-square lock unlock (4 cases), and exactly ten of eleven unlock in a chorded directed hexagon (8 cases). In the last eight, the only useless movable edge is its antipodal chord. Every one of the four fixed-port attachment edges and all six hexagon edges unlock in all 24 signs.

Hence a physical edge-freedom argument on the receiver is especially promising: for a two-lift receiver, it is unnecessary to identify an arbitrary extra eight-bit assignment. A genuinely movable hexagon edge, or either fixed port's attachment, already suffices. The remaining task is to show that at least one such edge can be made movable in the actual central-plus-private collar; the existence of this local resource does not prove that step. The general degree-nine selector and unrestricted #151 remain open.

## 4. Replay addendum

Use the standalone JS in the pinned preceding note. In its terminal branch, immediately after calculating q and entering the loop `for(let a of local)if(a.t.O.some(o=>(q&~o)===0))`, insert the following after constructing X. Add `const locks={}, freedom={};` above the atlas loop. After the replay, print locks and freedom. This is an exact extension of the same independently regenerated source and receiver universe, not a different sample.

```js
if(a.t.key==="4:10"||a.t.key==="4:10,12"){
 const proj=m=>blocks.reduce((s,b,j)=>s|((m&b)?1<<j:0),0);
 // Add argument c to go(j,m,c), initialize c=0 and pass c unchanged
 // for the first child, c|(1<<j) for the second child.
 for(let bad of a.t.O.filter(o=>(q&~o)===0)){
  let good=[];
  for(let e=0;e<E.length;e++){
   let mm=(1n<<256n)-1n;
   for(let k=0;k<E.length;k++)if(e!==k)mm&=filters[k][c>>k&1];
   if(proj(mm)&~bad)good.push(e);
  }
  let key=[a.t.key,X.length,good.length].join(",");
  freedom[key]=(freedom[key]||0)+1;
  if(X.length!==2)continue;
  const S=X[0]^X[1],U=Array.from({length:8},(_,j)=>j).filter(j=>S>>j&1);
  const F=Array.from({length:8},(_,j)=>j).filter(j=>!(S>>j&1));
  const N=F.map(f=>E.filter(e=>e.includes(f)).map(e=>e[0]===f?e[1]:e[0]).sort());
  const D=E.filter(([j,k])=>(S>>j&1)&&(S>>k&1));
  const PP=P8.filter(p=>S>>p&1);
  let found=0;
  for(let C of perm(U.slice(1)).map(p=>[U[0],...p])){
   if(C[1]>C[5])continue;
   const ce=C.map((u,k)=>[u,C[(k+1)%6]]);
   const ix=([u,v])=>E.findIndex(([a,b])=>a===u&&b===v||a===v&&b===u);
   if(ce.some(e=>ix(e)<0))continue;
   if(![...N,PP].every(p=>p.length===2&&Math.abs(C.indexOf(p[0])-C.indexOf(p[1]))===3))continue;
   found++;
   const chord=D.filter(([a,b])=>!ce.some(([u,v])=>a===u&&b===v||a===v&&b===u));
   const direction=ce.map(([u,v])=>(X[0]>>u&1)===(c>>ix([u,v])&1)?-1:1);
   const directed=direction.every(a=>a===direction[0]);
   if(!F.every(f=>P8.includes(f)))throw Error("fixed sites not ports");
   if(chord.some(ch=>[...N,PP].some(p=>String([...p].sort())===String([...ch].sort()))))throw Error("chord repeats marked axis");
   if(!ce.every(e=>good.includes(ix(e))))throw Error("hexagon edge not movable");
   if(E.some((e,k)=>F.some(f=>e.includes(f))&&!good.includes(k)))throw Error("fixed-port edge not movable");
   if(chord.length===1&&good.includes(ix(chord[0]))===directed)throw Error("chord exception");
   const key=[String(N[0])===String(N[1]),chord.length,directed].join(",");
   locks[key]=(locks[key]||0)+1;
  }
  if(found!==1)throw Error("unexpected hexagon multiplicity");
 }
}
```

## 5. Three older routes

- [September LRC14 actual antipodal consumer](https://github.com/eliottcassidy2000/math/blob/776c27101885322b740d063094e141b6bb551e24/05-knowledge/results/lrc14_antipodal_consumer_transport_overnight_hexagon_sep05.md) keeps an actual two-point antiphase certificate, even when a scalar body floor fails. Here the two ports are opposite actual sites, not arbitrary equal-distance coordinates.
- [Moore hexagon overlap and five unchanged pins](https://github.com/eliottcassidy2000/math/blob/776c27101885322b740d063094e141b6bb551e24/research/moore-hexagon-overlap-and-exact-five-unchanged-pins.md) distinguishes antipodal length-three branches from distance-two placement. Our triangle-NAE lock now literally contains those two geometric types, joined by length-two ears.
- [Full radius chord, Gauss square-sum cap and poset obstruction](https://github.com/eliottcassidy2000/math/blob/776c27101885322b740d063094e141b6bb551e24/research/full-radius-chord-gauss-square-sum-leaves-and-poset-obstruction.md) produces an induced C6 with vanishing signed label sum. The new switch lemma explains why the orientation of a named chord still matters: the same six sites may use a directed hexagon or two directed squares.

This is a concrete synthesis of the prior chorded Young wedge, antipodal LRC and Moore work with Hadamard's newly bounded receiver. It does not assert any implication between the associated open problems.
