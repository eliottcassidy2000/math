# Paid crossings across the two Petersen exits

[Kintali's integral-drawing preprint](https://hexagonmath.org/pdf/2612.03660v1), particularly Theorem 12 and Section 6, does not solve five fixed distance constraints by choosing an arbitrary hub. It chooses a paid pentagonal rim while drawing the surrounding pieces and then uses prescribed cyclic order and reserved arcs in two extension tasks. The transferable information is the *order of named ports*, not just the number of paid sides. The [archived Petersen integer-flow comparison](https://github.com/eliottcassidy2000/math/commit/e2d995a66342d88d6bd15a1e2916586cd614891a) has two different exits: contract any perfect matching to obtain K₅, or delete a vertex and suppress its three degree-two neighbors to obtain K₃,₃. We keep crossing marks through these operations.

## Exact ordinary crossing census

We use good drawings: transverse pairwise crossings only, no self-crossings, and no crossing between adjacent edges. The ordinary minima of K₅, K₃,₃ and Petersen are 1,1,2; the coordinate witnesses in the replay establish the upper bounds. The first two lower bounds follow from Euler. For Petersen, deleting any edge leaves a subdivision of K₃,₃: retain the Petersen-minus-vertex subdivision by choosing one endpoint of the deleted edge as the deleted vertex. Thus there cannot be just one crossing, and in any optimal two-crossing drawing no original edge can participate twice (otherwise its deletion would remove both crossings).

**Exactly 60 labelled two-crossing schemes are possible in Petersen, in one S₅ orbit.** The four crossed edges are always a matching. They leave two nonadjacent vertices untouched; each of the 30 nonadjacent pairs is the untouched pair in exactly two schemes. The edge set of a scheme uniquely determines which of its two crossings uses which pair. In the Kneser model with vertex labels the 2-subsets of {0,1,2,3,4}, one representative is

    (01–23) crosses (02–13);
    (03–14) crosses (04–12).

The untouched vertices are 24 and 34. Compare [Euler's convex-order minima](https://github.com/eliottcassidy2000/math/commit/84d3edb8658a0dcaff023db0902526cc3127d972): forcing all original vertices onto a convex rim is a different test and costs 5,3,9 crossings respectively.

**Why the census is exact.** List pairs of disjoint edges and select two crossing pairs on four distinct edges. This gives 2,100 schemes, reduced to 25 orbit representatives by the five-label action. Replace each named crossing by a degree-four vertex with alternating cyclic order of the four ports. At every cubic vertex there are two cyclic orders, and at a crossing there are the two orientations of the specified order. Face cycles are cycles of reversal followed by local successor. Since each planarization is connected, Euler characteristic 2 is equivalent to a sphere embedding of this rotation system. Conversely the marked vertex in such an embedding can be locally replaced by two arcs crossing, giving the original scheme. The replay exhausts the rotations up to global reversal. Only one orbit passes, and it has 60 elements. The fact that the four edges form a matching and that one fixed set has only one pairing can be read on all 60 images (or from the orbit of their 4-edge supports).

## What survives the minor operations

For each successful scheme there are **exactly two** perfect matchings disjoint from its four crossed edges. Contract either in small neighborhoods of uncrossed arcs. One crossed pair still has four distinct quotient endpoints. The other becomes a crossing between edges incident with a common vertex. Swapping their initial arcs to that crossing removes it without changing the independent crossing: neither edge has any other crossing. This recovers an optimal one-crossing K₅ drawing from an optimal Petersen drawing. Both matchings preserve the *same* crossing pair in the representative, namely the first listed pair. Thus the two crossings have intrinsically different roles in the K₅ exit, despite being unlabelled initially. This calculation transports by S₅.

For the other exit, deleting any of the eight vertices incident with a crossed edge removes exactly one crossing. Suppress the three degree-two vertices along their paths; this preserves the one remaining crossing in the resulting K₃,₃ drawing. Deleting one of the two untouched vertices need not remove either crossing. These are precise statements on the named crossing data; none asserts that straight-line rational lengths are preserved by the two minor operations.

## An unconditional integral drawing with straight crossed strands

For *each* graph above, and every crossing scheme in an optimal good drawing of that graph, there is an integer-coordinate polyline drawing with:
- the minimum number of crossings;
- each crossed original edge straight, with both pieces at the crossing of integer length;
- each uncrossed edge with at most one bend, each resulting segment of integer length.

The original straight witnesses in the replay realize one scheme. For K₅ and K₃,₃ all possible single crossings are one automorphism orbit, and Petersen's 60 are one orbit by the census. The crossed edges in the witnesses are vertex-disjoint, so perturb their two endpoints independently to rational points whose difference is a rational scalar times a rational unit direction. The rational unit circle is dense by its elementary rational parametrization. Choose all perturbations sufficiently small to preserve the crossing scheme and the noncollinearity of all triples of original vertices. Two intersecting paid segments meet at rational coordinates (solve their two rational line equations); rational affine division of a rational-length segment preserves rational length on both halves.

For any uncrossed edge with rational endpoints A,B, rationalize it with a single bend. Choose the bend near an off-line point arbitrarily close to the midpoint of AB. Intersect two nearby lines through A and B with rational unit directions; their intersection is rational and both lengths are rational. Use sufficiently thin strips along the original segments and disjoint angular sectors near shared vertices. Every disjoint noncrossing pair has positive clearance, so this simultaneous perturbation introduces no crossings. Clear a common denominator of every coordinate and every segment length. This is distinct from invoking Kintali on the planarization: that would pay every planarization edge straight in the prescribed embedding, but would not in itself put the opposite ports on one line when the crossing is restored. We straighten the crossed strands in any prescribed optimal scheme, accepting a bend on other edges. [Erdős’s separate placement construction](https://github.com/eliottcassidy2000/math/commit/240e20ddfb383a9fb5679bc581a28ce50f47e4b8) gives stronger total-bend bounds for the three graphs; the present theorem gives a short marked repair once the crossed edges form a matching. No claim that all original edges can be made straight at once follows.

Three archive draws: the [oriented square-sum reservations](https://github.com/eliottcassidy2000/math/commit/a3c03a81b4c34e801c8ef673e620bf6c0032043a) suggest independent short repairs in protected regions; the [golden marked pentagon](https://github.com/eliottcassidy2000/math/commit/ad8e35b08a856240cef8dd7ae51957796a0c50fb) keeps the cyclic action rather than the number of ports; the [Bott integral obstruction](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) motivates making the geometric and integral repairs separately. [Euclid's crossing-charge computation](https://github.com/eliottcassidy2000/abstract-structures/commit/0f6c8dd3ac0b5e2ddde26b1051e2f050c0353434) prices a different object, the circulation on the planarization, not the segment lengths.

## Exact replay

```js
const pairs=A=>A.flatMap((x,i)=>A.slice(i+1).map(y=>[x,y]));
const V=pairs([0,1,2,3,4]);
const data=V.map(v=>v.reduce((a,b)=>a|1<<b,0));
const E=pairs(data.map((_,i)=>i)).filter(([i,j])=>!(data[i]&data[j]));
const Eindex=new Map(E.map(([i,j],k)=>[i*10+j,k]));
const permutations=A=>A.length?A.flatMap((x,i)=>permutations(A.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
const acts=permutations([0,1,2,3,4]).map(p=>{
 const v=V.map(([i,j])=>data.indexOf((1<<p[i])|(1<<p[j])));
 return E.map(([i,j])=>Eindex.get(Math.min(v[i],v[j])*10+Math.max(v[i],v[j])));
});
const P=pairs(E.map((_,i)=>i)).filter(([i,j])=>E[i].every(x=>!E[j].includes(x)));
const code=(p,q)=>{let x=Math.min(...p)*15+Math.max(...p),y=Math.min(...q)*15+Math.max(...q);return Math.min(x,y)*225+Math.max(x,y);};
function plane(p,q){
 const N=12,EE=[],star=[];
 for(let h=0;h<2;h++){
  const [i,j]=h?q:p; const Q=[E[i][0],E[j][0],E[i][1],E[j][1]];
  star.push(Q.map(v=>{EE.push([10+h,v]);return EE.length-1;}));
 }
 for(let e=0;e<E.length;e++)if(!p.includes(e)&&!q.includes(e))EE.push(E[e]);
 const adj=Array.from({length:N},()=>[]);
 EE.forEach(([a,b],i)=>{adj[a].push(2*i);adj[b].push(2*i+1);});
 adj[10]=star[0].map(i=>i*2);adj[11]=star[1].map(i=>i*2);
 const M=2*EE.length,next=new Uint8Array(M),seen=new Uint8Array(M);
 for(let mask=0;mask<1<<(N-1);mask++){
  for(let i=0;i<N;i++){const L=adj[i],d=L.length,delta=(mask>>i&1)?d-1:1;
   for(let j=0;j<d;j++)next[L[j]^1]=L[(j+delta)%d];
  }
  let f=0; seen.fill(0);
  for(let i=0;i<M;i++)if(!seen[i]){f++;let j=i;while(!seen[j]){seen[j]=1;j=next[j];}}
  if(N-EE.length+f===2)return {mask,EE,adj};
 }
 return null;
}
const O=new Set, stats=[];
for(const [p,q] of pairs(P))if(p.every(x=>!q.includes(x))&&!O.has(code(p,q))){
 const os=new Set(acts.map(a=>code(p.map(x=>a[x]),q.map(x=>a[x]))));
 for(const x of os)O.add(x);
 stats.push({p,q,orbit:os.size,certificate:plane(p,q)});
}
const W=[
 [[25,18],[10,13],[17,27],[19,17],[16,18]],
 [[18,20],[6,16],[26,28],[14,18],[15,10],[16,4]],
 [[23,21],[20,16],[0,31],[23,14],[-3,30],[13,23],[0,29],[17,25],[10,33],[36,-23]]
];
function bare(G,W){
 const side=([a,b],[c,d],[e,f])=>(c-a)*(f-b)-(d-b)*(e-a);
 const ans=[];
 for(const [u,v] of pairs(G)){const [a,b]=u.map(k=>W[k]),[c,d]=v.map(k=>W[k]);
  if(side(a,b,c)*side(a,b,d)<0&&side(c,d,a)*side(c,d,b)<0)ans.push([u,v]);
 }
 if(pairs(W.map((_,i)=>i)).some(([i,j])=>W.some((x,k)=>k!==i&&k!==j&&side(W[i],W[j],x)===0)))throw Error("collinear");
 return ans;
}
const T=[pairs([0,1,2,3,4]),[0,1,2].flatMap(x=>[3,4,5].map(y=>[x,y])),E];
const raw=T.map((t,i)=>bare(t,W[i]));
if(raw.map(x=>x.length).join()!=="1,1,2")throw Error("coordinates");
const good=stats.filter(s=>s.certificate);
if(O.size!==2100||stats.length!==25||good.length!==1||good[0].orbit!==60)throw Error("schemes");
const G=good[0],D=new Map, supports=new Map;
for(const a of acts){
 const p=G.p.map(k=>a[k]),q=G.q.map(k=>a[k]);
 const left=V.map((_,i)=>i).filter(i=>![...p,...q].flatMap(k=>E[k]).includes(i));
 const key=[...p,...q].sort((a,b)=>a-b).join();
 if(supports.has(key)&&supports.get(key)!==code(p,q))throw Error("not unique");
 supports.set(key,code(p,q));
 const s=left.join();if(!D.has(s))D.set(s,new Set);D.get(s).add(code(p,q));
}
if(D.size!==30||[...D.values()].some(s=>s.size!==2))throw Error("root partition");
function match(start,A){
 if(A.length===5)return new Set(A.flatMap(k=>E[k])).size===10?[A]:[];
 return E.slice(start).flatMap((_,i)=>match(start+i+1,A.concat(start+i)));
}
const survivor=[];
const report=match(0,[]).map(A=>{
 const H=[...G.p,...G.q],Vimage=V.map((_,i)=>A.findIndex(e=>E[e].includes(i)));
 const overlap=A.filter(k=>H.includes(k)).length;
 const survive=[G.p,G.q].map(Q=>new Set(Q.flatMap(k=>E[k].map(x=>Vimage[x]))).size===4);
 if(!overlap)survivor.push(survive.indexOf(true));
 return [overlap,survive.filter(Boolean).length];
});
if(survivor.join()!=="0,0"||report.filter(x=>x[0]===0).length!==2||report.filter(x=>x[0]===0).some(x=>x[1]!==1))throw Error("quotient crossings");
console.log({schemes:O.size,orbits:stats.length,valid:good.map(x=>[x.p,x.q,x.orbit,x.certificate.mask]),raw,report});

```
