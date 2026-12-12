# Frozen-color seams: a chordal gluing theorem and the cost of choosing orientations

**PROVED.** This concerns one sufficient method for Erdős #151, not an equivalence to the conjecture.

## Fixed orientation: exact test, with a sharp chord condition

Let an incoming graph have an orientation D in which every triangle is a directed cycle, for example the cyclic orientation from a proper three-coloring. Given a vertex order, color an edge red if its arrow points forward and blue otherwise. Every directed triangle then has both colors. On the already colored edge subgraph S, keep every red arrow and reverse every blue arrow, obtaining the preference digraph P. An order extending the prescribed colors exists exactly when P is acyclic. Indeed, an order must place every tail before its head, so a topological order is both necessary and sufficient.

For fixed D, **every legal prescription on S is extendible by such an order iff S is chordal.** If a shortest directed cycle in P has a chord in S, one orientation of the chord or the other shortens the cycle. Thus a shortest cycle on a chordal S would be a directed triangle, which would use either all three original arrows of D or all three reversals. The corresponding frozen triangle would be monochromatic. Conversely, take an induced cycle of length ≥4 in S, treat its vertices as a tied block in a total order of blocks, orient the cycle coherently, and orient all other edges forward across blocks. No triangle of P is directed, but the cycle prevents an extending order. Converting arrows back against D gives a lawful frozen prescription. The condition concerns every prescription and this comparison method only; a nonchordal seam may extend by other means.

This proves a restricted #151 gluing theorem: assume a K₄-free host is assembled from pieces with cyclic triangle orientations, every triangle occurs in at least one piece, and the already colored edge subgraph in each incoming piece is chordal. Color the pieces in order. The red graph is triangle-free and hits every triangle; add every edge in no triangle to the red graph. It is still triangle-free and now hits every ambient inclusion-maximal clique of size ≥2. An independent set of size at least H(n) in that red graph avoids every such clique in the host. Seams need not be cliques or reconcile the pieces' proper vertex colorings. For example, take a triangle 012 and an isolated vertex 3 as seam, then add diamond 045/345 on one side and 167/367 on the other. The diamonds force 3 to have the same color as both 0 and 1 in a hypothetical global three-coloring; the glued host is not three-colorable despite both pieces being three-colorable.

## Variable orientation: NP-complete already on disjoint four-cycles

**Decision problem.** Given a tripartite incoming graph and colors prescribed on a set of edges, is there *some* cyclic triangle orientation D and *some* vertex order whose comparison colors extend the prescription? The problem is in NP. It is NP-complete even when the prescribed edges make vertex-disjoint undirected 4-cycles, all between the same two parts. In fact every instance of the reduction below has an ordinary legal edge-color extension.

Use the reference orientation A→B→C→A from the three parts. A triangle is cyclic after flipping exactly zero or three of its reference arrows. Hence all edges of each component of the edge–triangle incidence graph flip together and these component bits are independently choosable. This argument finds every orientation, not just orientations that come from proper colorings.

Reduce from NAE-3SAT with negations (three literals must not all have the same truth value). For completeness the reduction from [Karp's 3-SAT](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf) first replaces each clause x∨y∨z by NAE(x,y,z,F) with one common variable F, which can be taken false by complementing all variable values. Split NAE(x,y,z,F) as NAE(x,y,t) and NAE(¬t,z,F) with a fresh t. This split forbids exactly the cases where the four original literal values are equal: x=y pins t, z=F pins t in the other clause, and the two pins conflict exactly when all four are equal.

* For each variable create a private anchor edge u–w in A×B. For each clause put a disjoint four-cycle between A and B, prescribing the colors on precisely its four edges. From a fixed traversal, label those occurrences by the three clause literals, repeating the last.
* For each occurrence edge x–y with x∈A and y∈B, take its variable anchor u–w; add u–y, a private vertex c∈C, and the four edges from c to x,y,u,w. This gives exactly the triangles cxy, cuy, cuw. Indeed x–w is never added (all non-seam AB connectors run from a hub's u to a seam's y). Each C vertex belongs to only its own attachment. Different occurrences can share the added u–y only for the same variable, so distinct variable orientation bits never merge.
* Choose the frozen color on each occurrence so its preference arrow follows the traversal precisely when its literal is true. The two available colors swap the arrow before any global component flip; then the component flip toggles the truth value. A prescribed four-cycle is directed precisely when its four literal values are all equal. Since the preferred seam is a disjoint union of these cycles, it is acyclic exactly when the NAE instance is satisfied.

The graph is tripartite and hence K₄-free. Nevertheless there need not be a comparison solution. Conversely there is always an **ordinary** solution: color all AC edges red and all BC edges blue, and fill in unprescribed AB edges arbitrarily. Each triangle has one AC and one BC edge. Thus the hard part is choosing the comparison representation, not obtaining a #151 witness on this family. This differs from [frozen tetrahedral apex links](shannon_erdos151_frozen_tetrahedral_link_odd_faces_20261212.md), which can obstruct the actual edge-coloring extension.

A matrix dictionary retains the physical support of S and one orientation bit per supported unordered edge. Reverse the blue bits, then form the adjacency matrix of the preferences. The matrix is nilpotent over the integers precisely when the preferences are acyclic (its powers count directed walks). Completing a topological order extends the result to a transitive tournament on the same named vertices. For a variable D the edge–triangle components give the allowed simultaneous flips; allowing independent flips would erase exactly the clause test. This carries the [archived marked four-vertex pants boundary-sign idea](https://github.com/eliottcassidy2000/math/commit/812ba29cd0171c527da6653d0a38236765a830ca) into a different setting, with explicit bits and a closing criterion, not an arithmetic gluing claim.

## Exact hostile replay

Check all 4,096 ordered pairs of signed clauses on two variables against the actual named graph and every orientation assignment. This verifies the construction on repeated literals and on conflicting constraints, rather than just rechecking an abstract Boolean relation.

```js
const R=n=>Array.from({length:n},(_,i)=>i);
const ck=(b,m)=>{if(!b)throw Error(m);};
function fixture(n,clauses){
 const part=[],edge=[],at=new Map(),frozen=[];
 const v=p=>(part.push(p),part.length-1);
 const key=(a,b)=>a<b?a+","+b:b+","+a;
 function e(a,b){ck(a!==b&&part[a]!==part[b],"tripartite edge");const k=key(a,b);if(!at.has(k)){at.set(k,edge.length);edge.push([a,b]);}return at.get(k);}
 const anchor=R(n).map(()=>{const a=v(0),b=v(1);e(a,b);return [a,b];});
 for(const clause of clauses){
  const cycle=[v(0),v(1),v(0),v(1)];
  [clause[0],clause[1],clause[2],clause[2]].forEach(([i,neg],j)=>{
   const a=cycle[j],b=cycle[(j+1)%4],s=e(a,b),[x,y]=part[a]===0?[a,b]:[b,a], [u,w]=anchor[i],z=v(2);
   e(u,y);e(z,x);e(z,y);e(z,u);e(z,w);
   // At reference bit 0, the preference follows the cycle iff neg==1.
   const blue=+(part[a]===0)^neg;
   frozen.push({a,b,s,blue,i});
  });
 }
 const tg=[];
 for(let a=0;a<part.length;a++)for(let b=a+1;b<part.length;b++)if(at.has(key(a,b)))
  for(let c=b+1;c<part.length;c++)if(at.has(key(a,c))&&at.has(key(b,c)))
   tg.push([at.get(key(a,b)),at.get(key(a,c)),at.get(key(b,c))]);
 const P=R(edge.length),root=x=>P[x]===x?x:P[x]=root(P[x]);
 for(const [a,b,c] of tg)P[root(b)]=P[root(c)]=root(a);
 const roots=anchor.map(([a,b])=>root(at.get(key(a,b))));
 ck(new Set(roots).size===n&&new Set(P.map((_,i)=>root(i))).size===n,"exact orientation components");
 ck(frozen.every(({s,i})=>root(s)===roots[i]),"literal connection");
 ck(tg.length===12*clauses.length,"only intended triangles");
 const frozenBits=new Map(frozen.map(({s,blue})=>[s,blue]));
 const ordinary=edge.map(([a,b],i)=>frozenBits.get(i)?? +(part[a]+part[b]===3));
 ck(tg.every(t=>{const z=t.reduce((s,e)=>s+ordinary[e],0);return z===1||z===2;}),"ordinary extension");
 return {part,edge,tg,root,roots,frozen};
}
function actual(g,mask){
 const {part,frozen,root,roots}=g, out=part.map(()=>[]), indeg=part.map(()=>0);
 for(const {a,b,s,blue} of frozen){
  const x=mask>>roots.indexOf(root(s))&1,forward=Boolean(+(part[a]===0)^x^blue);
  const u=forward?a:b,v=forward?b:a;
  out[u].push(v);indeg[v]++;
 }
 const queue=R(part.length).filter(v=>indeg[v]===0);
 for(let k=0;k<queue.length;k++)for(const v of out[queue[k]])if(--indeg[v]===0)queue.push(v);
 return queue.length===part.length;
}
const lit=[[0,0],[0,1],[1,0],[1,1]],clauses=lit.flatMap(a=>lit.flatMap(b=>lit.map(c=>[a,b,c])));
let yes=0,no=0,assignments=0;
for(const c of clauses)for(const d of clauses){
 const F=[c,d],g=fixture(2,F);
 let sat=false;
 for(let x=0;x<4;x++){
  const expect=F.every(C=>new Set(C.map(([i,b])=>(x>>i&1)^b)).size===2);
  ck(actual(g,x)===expect,"literal equivalence");sat ||= expect;assignments++;
 }
 if(sat)yes++;else no++;
}
ck(yes===3312&&no===784&&assignments===16384,"replay totals");
console.log({yes,no,assignments});
```
