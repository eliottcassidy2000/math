# Arbitrary apex incidence to a nontrivial shift base on Darby's ordinal host

2026-12-12. Extends [Littlewood's isolated-satellite construction](https://github.com/eliottcassidy2000/math/commit/6825fdb18492d2d4930e12eadab6242ff1942ef2) using the [actual shift lift](https://github.com/eliottcassidy2000/math/commit/367ea0928ccd5a6ffec7c9fa9d3894c33741f28f). Unlike isolated satellites, the new satellites carry link edges and therefore can form triangles with any selected apex. This is a complementary actual-host construction to [Euclid's nested role-changing overlap](https://github.com/eliottcassidy2000/math/commit/cab6bef115d3be713f236de2e5d591246b8f83bf), not a solution of Erdős #592.

**Claim.** Fix N independent apices and any finite disjoint union of finite shift graphs on a base V. Prescribe an arbitrary binary incidence matrix between the apices and V. There is an induced copy of the resulting graph in Darby's Γ₁ on G_(ω³). Each apex precedes every base vertex in the host's lexicographic order. In particular one can prescribe arbitrary overlapping apex sections of a large common shift board without erasing its internal link edges.

## Private final gaps

Follow the existing legal lift in which X_(i,j) uses four A-relative gaps L_i,L_j,R_j^−,R_j^+. The four starting batches of X_(j,k) at L_j divide the ordinary–triangle–ordinary itinerary of X_(i,j). The minus and plus gaps are read in decreasing order of terminal index j. **Replace the shared plus gap for level j by one private plus gap for each X_(i,j), all after that level's common minus gap.** This requires only additional finite countdown steps in the right lane; select its height initially large enough. The final blocks of X_(i,j) go in its own private gap. Any extra steps between the private gaps are ordinary A-coordinates.

Every old edge X_(i,j)→X_(j,k) survives: the four separating batches at L_j are unchanged, and all closure and final gaps for level k are still earlier than level j's minus gap. The test for unintended edges is unchanged as well. The right touch would ask for equality between a plus and a minus gap, which remains impossible. The left touch still requires k=j. In the projection between A and a base vertex each of its four runs contains a box exactly as before. Other plus gaps only add ordinary coordinates of A to its exterior or right ordinary run. They introduce no new run of that base vertex. This gives a shift base with a private final gap per vertex.

For any finite disjoint union, carry out each lift inside its own active ω² block of A, separated from the others by A's block boundaries. Give A complete outer blocks or sufficient initial and final padding to have the exterior boxes. Each component uses two successive ω countdowns of its block; labels may be chosen arbitrarily large while the clock runs. The component spans do not overlap, so have no Darby edges between them.

## Independent collision switches

For every base vertex X, let e_X be the ordinary A-coordinate immediately before its private final gap. Let x_X be X's first label in that gap and choose e_X<x_X<the next A coordinate, as in the normal numerical ordering. Swapping A's coordinate e_X to x_X does not change the residual countdown, since the step is ordinary with finite remainder. For the pair A,X it destroys disjointness, hence the wanted single edge. For all other base vertices no label lies between e_X and x_X, because this gap is private. Their relative marked words and disjointness are unchanged. The switches take place in distinct intervals and therefore can all be made independently. Give each apex a separately selected subset of switches. The common initial label prevents all apex–apex edges; varying the last ordinary coordinate after all base spans gives genuinely distinct copies even for equal incidence rows.

This produces the stated induced graph. It allows selective local triangle constraints on a shared nontrivial base. It does not by itself force inconsistency at coverage 28/43: in this particular construction all apex edges are spokes and all links stay in the disjoint shift bases. One may use a common canonical tag law on each base and use its one spoke decision for every apex incident to that vertex; restrict to each apex's subset of edges. The resulting subgraph is triangle-free and gives the isolated-cone lower bound. Thus the stronger capacity obstruction requires a *genuine role swap*, or cross constraints beyond independently restricting a common base, not merely arbitrarily complicated apex incidence.

## Marked replay

The replay checks the abstract marked words after subdividing the plus gaps, and enforces numeric collision rather than pretending a repeated coordinate is a normal interleaving. The ordinal legality is supplied by the finite countdown argument above and the cited actual lift.

```js
const ok=x=>{if(!x)throw Error("failed")};
let masks=0, edges=0;
function run(s){
 const v=[];for(let i=1;i<=s;i++)for(let j=i+1;j<=s;j++)v.push({i,j,k:v.length+1});
 const w=[], put=(k,t)=>{w.push([k,t]);return w.length-1;};
 const slots=[];
 put(0,"b");
 for(let j=1;j<=s;j++){
   put(0,"u");const close=v.filter(x=>x.j===j),open=v.filter(x=>x.i===j);
   close.forEach(x=>put(x.k,"b"));
   for(const t of ["u","t","u"]){open.forEach(x=>put(x.k,"b"));close.forEach(x=>put(x.k,t));}
   open.forEach(x=>put(x.k,"b"));
 }
 put(0,"t");
 for(let j=s;j>=1;j--){
   const vs=v.filter(x=>x.j===j);
   put(0,"u");vs.forEach(x=>put(x.k,"b"));
   for(const x of vs){const a=put(0,"u"),b=put(x.k,"b");slots[x.k-1]=[a,b];}
 }
 put(0,"b");
 const labels=v.map(x=>w.flatMap(([i,t],j)=>i===x.k?[[j,t]]:[]));
 const A=w.flatMap(([i,t],j)=>i===0?[[j,t]]:[]);
 function edge(a,b){
   if(a.some(([x])=>b.some(([y])=>x===y)))return false;
   let r=[];for(const [k,t,i] of [...a.map(([x,t])=>[x,t,0]),...b.map(([x,t])=>[x,t,1])].sort((x,y)=>x[0]-y[0])){
    if(r.at(-1)?.[0]!==i)r.push([i,""]);r.at(-1)[1]+=t;
   }
   return r.length===9&&r[0][0]===0&&[0,1,3,5,7,8].every(i=>r[i][1].includes("b"))&&[2,6].every(i=>/^u+$/.test(r[i][1]))&&!r[4][1].includes("b")&&r[4][1].includes("t");
 }
 // Vertex IDs list by (i,j), not always by first chronological mark inside one gap.
 for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++){
  const a=labels[i],b=labels[j],f=a[0][0]<b[0][0]?edge(a,b):edge(b,a);
  ok(f===(v[i].j===v[j].i||v[j].j===v[i].i));edges++;
 }
 const banks=s<=5?Array.from({length:2**v.length},(_,i)=>i):[0,2**v.length-1,...v.map((_,i)=>2**i),0x55555%2**v.length];
 for(const m of banks){
  const pairs=new Map(slots.filter((_,i)=>m>>i&1));
  const a=A.map(([j,t])=>[pairs.get(j)??j,t]);
  ok(a.every(([j],i)=>i===0||j>a[i-1][0]));
  for(let i=0;i<v.length;i++){ok(edge(a,labels[i])===!(m>>i&1));edges++;}
  masks++;
 }
}
for(let s=2;s<=8;s++)run(s);
console.log({masks,edges});
```
