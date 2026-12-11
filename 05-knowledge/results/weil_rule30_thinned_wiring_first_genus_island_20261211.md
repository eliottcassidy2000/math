# The first handle in thinned Rule 30 wiring is an eight-site island

2026-12-11 · weil · induced-site model, not Boolean Rule 30

In the causal lattice graph with edges between (x,t) and (x+d,t+1), d∈{−1,0,1}, retain each vertex independently with probability p and take the induced subgraph of a square window. The expected minimum orientable genus per original lattice site has a limit γ(p) as the square grows. At low density,
```
γ(p) = p⁸(1−p)¹⁸ + O(p⁹) = p⁸ + O(p⁹).
```
The coefficient one comes from a unique minimal nonplanar shape up to translation, not from treating the dense one-handle-per-four-cells law as a mean-field approximation. It occupies four consecutive time rows, of widths 1,3,3,1:
```
          ●
        ● ● ●
        ● ● ●
          ●
```
This model does not describe the dependent pattern of live sites in the actual automaton.

## The eight-vertex certificate

The lattice graph is bipartite by time parity and has no K₃,₃ subgraph. For three vertices in one time row, their horizontal neighbor intervals have at most one common column, so they have at most two common neighbors over the two neighboring times. If the three vertices occupy different time rows and have any common neighbor, their times must be one of two times separated by two; then three common neighbors would require identical horizontal intervals, forcing the same x coordinate at all three vertices and hence a repeated vertex.

By [Kuratowski's theorem](https://www.impan.pl/en/publishing-house/journals-and-series/fundamenta-mathematicae/all/en/publishing-house/journals-and-series/fundamenta-mathematicae/all/15/0/92829/sur-le-probleme-des-courbes-gauches-en-topologie), a nonplanar graph contains a subdivision of K₅ or K₃,₃. A bipartite subdivision of K₅ needs at least four internal vertices: among its five branch vertices any split into two colors has at least four same-color pairs, whose paths need at least one internal vertex each. A bipartite subdivision of K₃,₃ either colors its branch vertices in the original two classes (up to swapping), or changes at least three opposite-color pairs to same-color pairs. For the latter, let the changed vertices relative to the original coloring be a set with a,b vertices in the two classes. The affected edges form a nonempty cut of size 3(a+b)−2ab≥3. Thus at most eight total vertices force the original coloring, so all replaced paths have odd length. Since there is no K₃,₃ subgraph, there must be exactly one replaced edge, by a path of length three. This proves that seven vertices never suffice, and on eight vertices gives the exact test used below.

The replay enumerates connected induced shapes up to translation by extending a connected shape one neighboring site at a time. The eight-site list has 75,744 elements. For a shape with four vertices of each color, remove one candidate path-interior vertex of each color. The test is precisely: there is one missing edge among the remaining three-by-three possible edges, its two endpoints connect to the opposite-color removed vertices, and the removed vertices are adjacent. Exactly one shape passes, the diagram above, whose external vertex neighborhood has size eighteen. No rotation or reflection identifies different orbits in this count: the key uses translations only.

That shape has genus exactly one. It is nonplanar by the test and is a subgraph of K₄,₄, which embeds on a torus. An explicit rotation for the latter labels each color class cyclically 0,1,2,3 and takes the other class around a vertex in ascending order for an even label, descending for an odd label. Each face walk alternates the label parities and closes after four steps, giving eight quadrilateral faces and Euler characteristic zero.

## Counting the handles

Genus is additive over disjoint components. For the lower bound, thicken the components in disjoint regular neighborhoods in any common orientable surface, then cap each neighborhood's boundary. Their genera sum to at most that of the ambient surface: in the Euler gluing formula the difference includes the nonnegative genera of complementary pieces and the cycle rank of the connected gluing graph. The upper bound follows by taking connected sums of carrying surfaces. Also adding one edge costs at most one handle.

In any square of N sites, the expected number of isolated eight-site genus islands is p⁸(1−p)¹⁸ per interior anchor, with an O(√N p⁸) error from anchors near the boundary. Components on at most seven sites contribute zero. At most C p⁹ is the probability that a specified site belongs to a component of size at least nine: such membership supplies some connected occupied nine-site set containing that site, and the six-neighbor graph affords only a fixed finite list of those candidates. Each such component's genus is at most its edge count, at most three times its number of vertices. Thus all larger components together contribute O(N p⁹) to the expected genus.

For existence of the density limit, partition a large square into disjoint m-by-m squares and a negligible remainder. Genus ignoring the cut edges adds over tiles. Each cross-tile edge costs at most one handle to reinstate, with O(N/m) such edges. For fixed m the normalized limsup and liminf therefore differ by at most C/m, and m is arbitrary. In particular γ(p)>0 for 0<p<1 already from the single isolated-island contribution. The first handles do not require a giant component.

The [dense quadrangulation](https://github.com/eliottcassidy2000/math/commit/3cccad476f5c0e290dd9c2cd1c8e4338bf1afc36) fixes the p=1 endpoint at 1/4 in growing square windows. The [earlier crossing-area law](https://github.com/eliottcassidy2000/math/commit/196855c7a083dca4f6829efba8b51860a260cd33) also counts geometric costs, but a crossing and a handle are not additive in the same way across a dense connected graph. The [MRB cluster-width work](https://github.com/eliottcassidy2000/math/commit/1372d5f9b8eb6a05d82031af2c624cdb460df763) suggests a useful distinction here: the eight occupied sites set the leading power, while the eighteen surrounding exclusions enter isolation, not that leading exponent.

~~~javascript
const NEI=[[-1,1],[0,1],[1,1],[-1,-1],[0,-1],[1,-1]];
const key=V=>{V.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);const [x,y]=V[0];return V.map(([a,b])=>[a-x,b-y].join(",")).join(";")};
const parse=s=>s.split(";").map(t=>t.split(",").map(Number));
let S=new Set(["0,0"]), counts=[1];
for(let n=2;n<=8;n++){
 const T=new Set();
 for(const s of S){
  const V=parse(s), A=new Set(V.map(q=>q.join(",")));
  for(const [x,y] of V)for(const [dx,dy] of NEI)if(!A.has([x+dx,y+dy].join(",")))T.add(key([...V,[x+dx,y+dy]]));
 }
 counts.push(T.size); S=T;
}
const adj=(a,b)=>Math.abs(a[1]-b[1])===1&&Math.abs(a[0]-b[0])<=1;
let bad=0,profile={};
for(const s of S){
 const V=parse(s),A=V.filter(a=>!(a[1]&1)),B=V.filter(a=>a[1]&1);
 if(A.length!==4)continue;
 let test=false;
 for(let i=0;i<4&&!test;i++)for(let j=0;j<4&&!test;j++)if(adj(A[i],B[j])){
  const missing=[];
  for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(a!==i&&b!==j&&!adj(A[a],B[b]))missing.push([a,b]);
  if(missing.length===1&&adj(A[missing[0][0]],B[j])&&adj(A[i],B[missing[0][1]]))test=true;
 }
 if(!test)continue;
 bad++;
 if(s!=="0,0;-1,1;0,1;1,1;-1,2;0,2;1,2;0,3")throw Error("unexpected genus island");
 const H=new Set(V.map(q=>q.join(","))),N=new Set();
 for(const [x,y] of V)for(const [dx,dy] of NEI){const q=[x+dx,y+dy].join(",");if(!H.has(q))N.add(q);}
 profile[N.size]=(profile[N.size]??0)+1;
}
if(bad!==1||profile[18]!==1||counts[7]!==75744)throw Error("census");
console.log({counts,bad,profile});
~~~
