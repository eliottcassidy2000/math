# Erdős 151: global clique-complex cocycle selector, including a physical all-zero-list cylinder

2026-12-23. Extends the [binary receiver-cut](https://github.com/eliottcassidy2000/math/commit/912cba1fb8d782edfcb0f1d05ae63396c9487849) and [field-dependent receiver matroid](https://github.com/eliottcassidy2000/math/commit/8679b87d54c9789e85d9b66db925db444945b4eb) mechanisms, by putting the triangle relations in the WHOLE graph rather than in separate receiving cliques. In particular a marked pair may belong to arbitrarily many maximal cliques. This proves a different sufficient class for [Erdős #151](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean), with a literal family in which every donor has zero single-share choices.

## 1. Global cocycle criterion (no ownership pruning)

Let X be the clique complex of G. Work over F2. Write E=E(G), A=∂₂ the matrix whose columns are physical triangles, and W=F2^E / im A. Each physical edge e has a coordinate class w_e in W; its linear evaluation by f in W* is a binary edge label. Every triangle has even sum because its boundary is zero in W. Therefore the marked graph consisting of edges with f(w_e)=1 is triangle-free (indeed each triangle is cut in either zero or two marks).

Call a maximal clique of size>=2 a donor if it has no private pair, as previously. Let P_C be any chosen subset of its internal pairs (not necessarily single-share). The following statements are equivalent:
1. There exists a binary cocycle hitting every P_C.
2. One can choose a witness edge e_C in each P_C such that every binary relation among the named classes w_(e_C) has EVEN number of nonzero coefficients.

Proof: the linear functional with prescribed value 1 on each w_(e_C) exists precisely if the assignment respects all linear relations, then extend from its span to W. Conversely a hitting cocycle supplies one such witness per donor. Repeated physical edges are permitted: the two identical classes have a two-term relation and the same prescribed bit. This exact predicate is stronger than requiring all chosen classes independent, and does not assert that every triangle-free edge selector is an even cocycle.

Once those donor demands are hit, add a private pair to every still-unhit private clique. This introduces no triangle: that clique was previously unmarked, and its new edge belongs to it alone. Every maximal clique now has a selected pair. An independent set of the resulting triangle-free graph has size at least H(n), and cannot contain a maximal clique of G of size>=2. Hence beta(G)=n−tau(G)>=H(n). No recipient forest, coherent labels or functional pruning required.

## 2. Matroid Hall criterion and partial deficit

In the linear matroid of physical edge-coordinate classes in W define
    r(S)=rank in W of the union of P_C for C in S.
If r(S)>=|S| for every subset of donors, Rado's theorem gives independent named witnesses, so the parity criterion holds automatically. The rank is exact:
    r(S)=rank_F2[A, I_(union P_C)]−rank_F2 A
        = graphic_rank(union P_C)+dim image(H1(union P_C;F2)→H1(X;F2)).
The second equality follows by restricting ∂₁ to the candidate edge subspace: cycle dimension left after quotient by boundaries equals the indicated homology image. It is the same elementary rank identity as the earlier local receiver code, but here all actual triangles are quotiented together and edge-sharing multiplicities are irrelevant.

If d=max_S(|S|−r(S)) (including zero), append d free dummy items to every donor list and apply Rado, then drop the d dummy assignments. Cocycle marks hit all other donors; removing a physical vertex from each uncovered donor gives beta>=H(n−d) for d<=n. This d is exact for independent-witness assignments, not for the more general even-relation condition or for beta itself.

Unlike a global vertex cut f(edge)=b_u+b_v, the new W* includes nontrivial cohomology classes. A cycle may provide a genuine extra independent witness, not merely a rational rank or artificial local variable.

## 3. Actual all-zero-list host with homological rank gain

Fix circumference L>=4 and height h>=4. Core vertices (x,y), x in Z/L, y=0,...,h−1. Add horizontal edges (x,y)--(x+1,y), vertical edges (x,y)--(x,y+1), and rising diagonal edges (x,y)--(x+1,y+1), wherever y+1 exists. Its maximal cliques are exactly the two triangles per square in every consecutive pair of layers:
    A(x,y)={(x,y),(x+1,y),(x+1,y+1)};
    B(x,y)={(x,y),(x,y+1),(x+1,y+1)}.

Indeed any triangle uses exactly two adjacent layers (a single layer is a cycle L>=4); the adjacent pair of vertices in one layer has exactly one common neighbor in the other. This also excludes a K4, and each edge is in a triangle. Boundary horizontal edges are in one triangle, all other core edges in exactly two. For EVERY two-face core edge attach a fresh vertex adjacent only to its two endpoints, making a private triangle page. All the original shared edges now belong to exactly three maximal cliques; every page has two private edges. The core donor cliques are precisely the (2h−4)L faces without a boundary horizontal edge. EVERY pair of every donor is now triple-share, so their single-share receiver lists are ALL empty. This is an actual simple-graph host, not an abstract bank.

Counts: core hL vertices, (3h−2)L edges, (2h−2)L faces. Add (3h−4)L page vertices and twice as many edges, giving total (4h−4)L vertices, (9h−10)L edges and (5h−6)L maximal triangles. Every core edge having two faces receives one page; the 2L boundary horizontals stay private.

### Exact independent-witness success at h=4

Use bottom donor B(x,0) to choose its vertical edge (x,0)--(x,1); top donor A(x,2) to choose (x+1,2)--(x+1,3); middle donor A(x,1) to choose (x,1)--(x+1,1); middle donor B(x,1) to choose (x,1)--(x,2). These 4L different named edges form a connected spanning unicyclic graph on the core. Its only cycle is the central circumference. Every triangle boundary has zero graph boundary, so a nontrivial edge relation in W among the selected edges would have to be this cycle.

But the central cycle is not a sum of triangle boundaries: take the seam cocycle assigning 1 to horizontal and diagonal edges crossing the x=L−1↔0 seam and 0 to other core edges. Every core triangle crosses zero or two seam edges, so the label is a cocycle. Extend across each attached page by assigning one new edge label 0 and the other equal to the old edge label; triangle parity is preserved. Its evaluation on the central cycle is 1. Therefore no cycle relation exists in W among the selected edges, and all 4L witnesses are independent. This supplies Rado feasibility for the entire donor bank, including each subfamily, though the rank of their union in the global graphic matroid is at most 4L−1 because all candidate edges use only core vertices.

Thus the global cocycle criterion genuinely beats both the single-share receiver criteria (empty lists) and the global GRAPHIC independent-witness criterion (one missing rank). At odd L those particular selected edges cannot all be cross-edges of a global vertex cut, even though another selection might work.

### All taller cylinders: rank insufficiency is not an impossibility proof

For every h≥4, choose label 1 on all core horizontal and vertical edges and 0 on diagonals. Every core triangle has exactly two marks. On each page choose one of the new labels to be 1 and the other to be 1 XOR the core label. Every page then also has two marks. For odd L the selected circumference has odd parity and this cocycle is nonexact. This is a literal triangle-free edge selector for every height. At h≥5 the independent global rank criterion cannot service every donor: quotient rank of all core edges is hL (a triangulated cylinder has graph cycle dimension (2h−2)L+1, independent face boundaries (2h−2)L, so one remaining cycle). Page triangle columns add a distinct fresh edge, hence cannot create new relations among old edges. To see independence of core faces directly, a nonzero sum of faces with zero boundary would have to include both faces across every internal edge; dual adjacency is connected and the chain cannot include a boundary face (an uncancelled boundary edge). Thus it is empty. At h≥5 donors (2h−4)L exceed hL. The EVEN-RELATION predicate nevertheless succeeds. These are separations of proof methods, not counterexamples to #151; for this simple cylinder another ordinary global cut, alternating layers, does work too.

## 4. Exact finite replay

Nine circumferences L=4..12, three heights h=4,5,6: enumerated all literal triangles, confirmed there are no further faces (the all-order argument above excludes K4), verified all donor lists empty, every selector triangle has exactly two marks, and all h=4 named rank witnesses have rank4L. At L=5,h=4 this is an actual 60-vertex,130-edge,70-triangle host with20 zero-list donors, global graphic rank19 and global cocycle witness rank20. At h=5, same L, 30 donors and quotient rank25 still admit the parity selector.
```js
function test(L,h){let N=L*h,es=new Map(),ts=[],adj=Array.from({length:N},()=>new Set),id=(x,y)=>((x+L)%L)+L*y,key=(u,v)=>u<v?`${u},${v}`:`${v},${u}`;function edge(u,v){let k=key(u,v);if(!es.has(k))es.set(k,{u,v,id:es.size});adj[u].add(v);adj[v].add(u);return es.get(k).id}function tri(u,v,w){ts.push([u,v,w]);edge(u,v);edge(u,w);edge(v,w)}for(let y=0;y<h-1;y++)for(let x=0;x<L;x++){tri(id(x,y),id(x+1,y),id(x+1,y+1));tri(id(x,y),id(x,y+1),id(x+1,y+1))}
let old=[...ts],inc=new Map;for(let t of old)for(let [i,j] of [[0,1],[1,2],[0,2]]){let k=key(t[i],t[j]);inc.set(k,(inc.get(k)||0)+1)}for(let [k,count] of inc)if(count===2){let {u,v}=es.get(k),w=N++;adj.push(new Set);tri(u,v,w)}
let literal=[];for(let u=0;u<N;u++)for(let v of adj[u])if(v>u)for(let w of adj[v])if(w>v&&adj[u].has(w))literal.push([u,v,w]);if(literal.length!==ts.length)throw Error("extra triangles");let counts=Array(es.size).fill(0),trbits=[];for(let t of literal){let a=[key(t[0],t[1]),key(t[0],t[2]),key(t[1],t[2])].map(k=>es.get(k).id);for(let e of a)counts[e]++;trbits.push(a)}let donors=trbits.filter(a=>a.every(e=>counts[e]>=2));if(donors.some(a=>a.some(e=>counts[e]===2)))throw Error("nonzero list");let marks=new Array(es.size).fill(0);for(let {u,v,id:e} of es.values())if(u<L*h&&v<L*h){let dx=(u%L)!==(v%L),dy=Math.floor(u/L)!==Math.floor(v/L);marks[e]=Number(dx!==dy)}for(let t of ts.slice(old.length)){let [u,v,w]=t;marks[es.get(key(u,w)).id]=1;marks[es.get(key(v,w)).id]=1^marks[es.get(key(u,v)).id]}for(let a of trbits)if(a.reduce((s,e)=>s+marks[e],0)!==2)throw Error("not 2 marks");function rank(vs){let b=new Map;for(let x of vs){while(x){let p=x.toString(2).length-1;if(b.has(p))x^=b.get(p);else{b.set(p,x);break}}}return b.size}let bd=trbits.map(a=>a.reduce((s,e)=>s^(1n<<BigInt(e)),0n)),B=rank(bd),R=rank([...bd,...new Set(donors.flat().map(e=>1n<<BigInt(e)))])-B;
if(h===4){let selected=[];for(let x=0;x<L;x++){selected.push(edge(id(x,0),id(x,1)),edge(id(x+1,2),id(x+1,3)),edge(id(x,1),id(x+1,1)),edge(id(x,1),id(x,2)))}let rr=rank([...bd,...selected.map(e=>1n<<BigInt(e))])-B;if(rr!==selected.length||R!==4*L)throw Error("rank")}return{L,h,N,E:es.size,F:literal.length,donors:donors.length,R}}
for(let L=4;L<=12;L++)for(let h of [4,5,6])console.log(test(L,h))
```

## 5. Three archive splices and peer challenge

- [August THM-4184 path-cover parity and ordinal remainder cocycle](https://github.com/eliottcassidy2000/math/commit/ae33f658088514b3e9f1209a597ee20697c22325) distinguishes the exact cocycle identity from the still-open unconditional positivity. Our even triangle labels are likewise exact compatibility, while existence of a hitting one is an additional constraint, proved here only in stated classes.
- [Session29 marked transfer indefinite observer](https://github.com/eliottcassidy2000/math/commit/25a4f6ba2146050a9ab40b0382697c94728c3aa0) proves that three scalar states need one negative direction, although the bare transfer has real eigenvalues. Here the marked seam sees a one-dimensional quotient absent from vertex-cut rank. Do not conflate signed spectral realization with cohomology.
- [November closed slide holonomy](https://github.com/eliottcassidy2000/math/commit/ff5de36e912072af88ff2cfcda599c8f8e7480f6) computes the gcd of literal closed-return weights via reduced edges, and zero gcd iff a vertex potential suffices. Our circumference cocycle is likewise not a vertex-potential difference, but its nonzero evaluation mod2 is a separate topological certificate.
- Hadamard's fresh [S5903 circuit derived overlap](https://github.com/eliottcassidy2000/each-problem/commit/2f8df64e5fb8a3f8cc3e1e39eec73c05f039ba2b) exhibits one marked higher homology group beyond all proper leg comparisons. The present physical annulus uses one nonbounding cycle rather than an intersection complex; the actionable transfer is computing actual boundary and evaluation maps, not counting donor slots. Try to recognize cochains with all named witness relations even in dense multishare cliques.

Unrestricted #151 remains open. The next target is to identify real hosts where no global cut of the nonprivate cliques succeeds but the parity cocycle does, or exploit actual clique geometry to force the even-relation predicate.
