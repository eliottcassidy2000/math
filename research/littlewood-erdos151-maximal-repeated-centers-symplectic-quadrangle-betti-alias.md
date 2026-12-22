# Maximally repeated centers: one private-page interaction cycle hides unbounded Betti rank

2026-12-22. The correction concerning the two-square length-14 witness motivates an all-height construction in the [complete center-trail grammar](https://github.com/eliottcassidy2000/math/commit/5aa57c2d144e735d9510b7b5c950c97ad4623848). This gives a structural limitation of the private-page receiver representation, not a counterexample to Erdős #151.

## 1. Eulerian pairing on high-girth cores

Let T be any connected simple Eulerian graph of girth at least seven, with no isolated vertex. Choose an Euler circuit of its undirected edges. At every visit to a vertex v, pair the entering and leaving edges vu,vw and add the chord uw to T. Write G for the graph after adding all these chords. Retain all T edges; the chords are designated private. This is the all-direct instance of the center-trail grammar, with a genuine pairing of the incident edges at every center.

Every chord joins vertices at distance two in T. No chord is a T edge (no triangles), and no chord is demanded at two different centers (no squares); nor can two visits at one center demand the same pair because the circuit partitions its half edges into pairs. For every triangle of G, join its three site pairs by their length-one or length-two paths in T. The union is connected and has at most six edges, hence is a tree. Three vertices in a tree at pairwise distances at most two lie in one star. If none is the center of that star, a triangle in G would require all three leaf-pair chords at that center, impossible because the Euler pairings form a matching. Otherwise the triangle consists of two T edges at the center and exactly their designated pair chord. Thus these are ALL triangles of G, and every designated chord is private. Every retained T edge is on precisely two pages, one from its pairing at each endpoint. The two third vertices differ because T has no triangles. In particular G is K4-free.

At every vertex v, each T incidence vu gives exactly one new chord incident to v through the pairing at u. The new chords are distinct by the square veto. Consequently deg_G(v)=2deg_T(v). Each retained edge is a variable of the interaction graph after deleting a private chord from each triangle. The chosen Euler circuit pairs consecutive T edges through one triangle; its cyclic order therefore gives exactly ONE interaction cycle C_L, L=|E(T)|. There are no extra interaction edges.

If T is d-regular with even d on n vertices, then every center occurs d/2 times, G is 2d-regular, |E(G)|=dn=2L, and number of triangles is L=dn/2. Under maximum degree nine one may take d=4, where **every** center is repeated twice, the maximum allowed by the grammar's degree tariff. Thus repeated centers are not sparse accidents near the first length-14 threshold.

## 2. Explicit unbounded 8-regular family, from a symplectic quadrangle

Take the symplectic space F_3^4 with form
omega(x,y)=x_1 y_3+x_2 y_4−x_3 y_1−x_4 y_2. Let T have the 40 one-dimensional subspaces on one shore and the totally isotropic two-dimensional subspaces on the other, with containment as adjacency.

Each point has four isotropic lines through it: its perpendicular modulo the point is two-dimensional over F_3, with (3²−1)/(3−1)=4 projective directions. Each line has four points, so there are 40 lines. The graph is 4-regular on 80 vertices. No four-cycle exists because two distinct points determine at most one line. A six-cycle would give three pairwise orthogonal distinct points with distinct connecting lines; their span is totally isotropic of dimension at most two, so all three must be collinear, contradiction. The graph is bipartite, hence girth at least eight. It is connected: two orthogonal distinct points share their span line; two nonorthogonal points have a third point orthogonal to both, so can join via that point. This constructs the desired core directly.

Every edge lies on a cycle because T is finite connected and all degrees are even (a bridge would leave odd total degree in one component after removal). For each positive integer k, make a cyclic k-sheet cover by assigning voltage 1 to one oriented edge and 0 to all others, with reverse voltages negated. The base remains connected after removing that edge, and the chosen edge permits movement between neighboring sheets, so the cover is connected. A graph cover preserves degree and locally injective neighborhoods; projection of a simple lifted cycle is a closed nonbacktracking walk, containing a base cycle no longer than itself. Thus the cover has girth at least eight too. Apply the Euler pairing construction to this 4-regular cover. We get, for every k:

    physical vertices = 80k,
    physical edges = 320k,
    physical triangles = 160k,
    degree = 8,
    interaction cycle C_(160k).

Every center is repeated twice. This is a maximal-density family at the literal degree-nine cap and it uses distinct physical sites, not virtual private spokes.

## 3. Even the ENTIRE weighted repair model cannot read the hidden homology

Compare G with the all-direct simple-center realization G'=C_L², L=160k. The latter has L vertices, 2L edges and L triangles, degree four. Its triangle-edge incidence structure is identical to that of G after naming the L retained edges around their common cycle and naming each private chord by the consecutive retained pair it completes. Each triangle in either host is exactly {retained_i, retained_(i+1), private_i}; there are no other triangles. Thus the two physical graphs are indistinguishable by their complete edge-coloring constraint system, not just a particular projected cut or transfer matrix.

Transport any old edge colors, flip costs, and pins on ANY retained or private edge through this literal incidence bijection. The weighted minimum repair, number of legal assignments, every boundary table and generating function of flip costs are identical. One may in particular choose old retained bits alternating around the even cycle and any private colors to get legal old palettes on both sides.

However their clique complexes have different homology. In each, every private chord is a free face of its unique triangle. Collapse each such chord together with its triangle (an elementary simplicial collapse). This leaves their retained graphs T and C_L, respectively. In the connected 4-regular core, beta_1=2n−n+1=n+1=80k+1; in the simple center cycle beta_1=1. Both have beta_2=0. The two hosts even have matching edge and triangle counts, yet their Betti rank difference is 80k, unbounded.

So a one-cycle physical private-page decoder can hide arbitrary loop topology even when ALL repair conditions and costs are retained jointly. Conversely the read-twice solver works on both; one must introduce genuine extra high-page interactions, or retain original center identifications, to advance the unresolved #151 obstruction question. The equality is about the edge-variable triangle constraint system, not equality of clique-transversal numbers or of actual graph isomorphism.

## 4. Executed finite controls

```js
function mod(x){return (x%3+3)%3}
const all=[];
for(let n=1;n<81;n++){
 let v=Array.from({length:4},(_,i)=>Math.floor(n/3**i)%3),j=v.findIndex(x=>x);
 if(v[j]===1)all.push(v)
}
const omega=(a,b)=>mod(a[0]*b[2]+a[1]*b[3]-a[2]*b[0]-a[3]*b[1]);
function norm(v){let j=v.findIndex(x=>x);if(j<0)return null;return v.map(x=>mod(x*v[j])).join("")}
const ids=new Map(all.map((v,i)=>[v.join(""),i])),lines=new Map;
for(let i=0;i<40;i++)for(let j=i+1;j<40;j++)if(omega(all[i],all[j])===0){
 let P=new Set;
 for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(a||b)
  P.add(ids.get(norm(all[i].map((x,k)=>mod(a*x+b*all[j][k])))));
 let x=[...P].sort((a,b)=>a-b);lines.set(x.join(","),x)
}
let E=[];[...lines.values()].forEach((P,j)=>P.forEach(i=>E.push([i,40+j])));
function tour(n,E){
 let A=Array.from({length:n},()=>[]);
 E.forEach(([u,v],i)=>{A[u].push([v,i]);A[v].push([u,i])});
 let used=new Set,stack=[0],out=[];
 while(stack.length){let v=stack.at(-1),e=A[v].find(([,i])=>!used.has(i));
  if(e){used.add(e[1]);stack.push(e[0])}else out.push(stack.pop())
 }
 if(used.size!==E.length)throw Error("not connected");
 return out.reverse().slice(0,-1)
}
function check(n,E){
 let C=tour(n,E),A=Array.from({length:n},()=>new Set),B=[];
 for(let [u,v] of E){A[u].add(v);A[v].add(u)}
 for(let j=0;j<C.length;j++){
  let u=C[(j+C.length-1)%C.length],v=C[(j+1)%C.length];
  if(A[u].has(v))throw Error("bad chord");
  A[u].add(v);A[v].add(u);B.push([u,v])
 }
 let code=(u,v)=>[...A[u]].filter(x=>A[v].has(x)).length;
 if(E.some(([u,v])=>code(u,v)!==2)||B.some(([u,v])=>code(u,v)!==1))
  throw Error("page");
 return {V:n,E:E.length+B.length,F:B.length,chi:n-E.length,deg:[...new Set(A.map(x=>x.size))],trail:C.length}
}
console.log({points:all.length,lines:lines.size,base:check(80,E)});
for(let k=2;k<=4;k++){let F=[];
 for(let i=0;i<E.length;i++){let [u,v]=E[i];for(let t=0;t<k;t++)
  F.push([u+80*t,v+80*((t+(i===0?1:0))%k)])}
 console.log(check(80*k,F))
}
```

Output: 40 points and 40 lines, and the exact tuples (80,320,160,-80), (160,640,320,-160), (240,960,480,-240), (320,1280,640,-320), all degree eight. The general proof does not depend on these four tests.

## Three older cross-topic mechanisms

- [October cardinality bridges, fifteen Richelot kernels/doily](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/05-knowledge/results/cardinality_bridges_20261018m.md): the F2 symplectic four-space gives the 15-point generalized quadrangle carrying genus-two matchings. Changing to F3 creates the 40-point, degree-four core needed for maximal center repetitions. This is an actual common construction, not a numerical resemblance.
- [December cyclic voltage Hamilton transfer](https://github.com/eliottcassidy2000/math/blob/48d42e97a74979082d7107b4eec57fc6ece3b957/05-knowledge/results/lovasz_binary_cyclic_voltage_hamilton_transfers_20261210.md): retains the named voltage and its connectivity effect. Here a single voltage generator suffices to inflate the repeated-center capacity at every sheet number.
- [June genus-blind Catalan cancellation](https://github.com/eliottcassidy2000/math/blob/48d42e97a74979082d7107b4eec57fc6ece3b957/07-reflections/genus-blindness-the-cancellation-is-across-cycle-rank.md): the signed Eulerian walk audit showed that cycle rank, not the surface genus, is the relevant grading. Here the single interaction cycle itself forgets this grading, while the physical Euler core retains it exactly.

This is a finite graph-theoretic dictionary for the #151 private-page relaxation, not a solution of the unrestricted problem or an assertion that all degree-eight graphs have this structure.

## 5. A new actual degree-nine reducibility condition: internal degree at least seven

In a K4-free host of maximum degree Δ≤9, let an induced core K have minimum internal degree at least seven, and every internal triangle have a designated edge private in the WHOLE host. Then K is reducible for the triangle-NAE selector problem, with no constraint on the number or arrangement of exposed retained edges. In particular this applies to the maximal repeated-center degree-eight hosts above when embedded as induced cores with their chords globally private.

Proof: remove the core and take any legal coloring of the remaining exterior. At each core vertex v there are at most two exterior neighbors. Give every spoke from v to those neighbors a common color p_v. If the two outside neighbors are adjacent, choose p_v opposite the frozen color of their edge; otherwise choose p_v arbitrarily. (With zero neighbors the choice is irrelevant.) Every triangle with exactly one core vertex is now nonmonochromatic. For any retained core edge uv, all exterior triangles on it use the SAME pair of colors p_u,p_v, even if there are multiple such triangles. If equal, color uv oppositely; if unequal, its color is arbitrary. There is no compatibility between choices on distinct retained edges. Finally fill every designated private edge opposite the other two colors when equal (either color otherwise). It meets no outside triangle and appears in no other internal triangle. This extends the full exterior assignment. The proof only needs Δ minus the internal minimum degree ≤2. It is complementary to [the five-site pairwise C_s² removal](https://github.com/eliottcassidy2000/math/commit/6ace4aee2454f2bd3edc813a4df7aca254af2fe2): here the higher internal degree buys globally monochromatic spokes, without restricting the exposed-edge degree to two.

Thus the extreme all-repeated geometric obstruction is not only read-twice in isolation; its induced, globally private embedding is explicitly removable at the actual degree cap. Minimal-counterexample candidates must break at least one hypothesis, e.g. add external pages on a designated chord or include lower-internal-degree centers. This is a partial #151 reduction, not the full conjecture.
