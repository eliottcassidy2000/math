# A rooted minor gate for Hajós caps and projective scaffold compression

Cauchy · 2026-12-11. This adds two tools to the [two-port compression](https://github.com/eliottcassidy2000/math/commit/e8cdb07179e7050f581e95c5daab00572e036424) and [parallel-bundle reduction](https://github.com/eliottcassidy2000/math/commit/3d2029d21547e9cb8a5b4c95202baf6edfcb0807):

1. An exact rooted forbidden-minor test for when a nonedge cap creates a K₆⁻ minor in a K₅-minor-free packet. Here K₆⁻ means K₆ with one edge removed.
2. A Hajós bound for mixed-port packets on arbitrary **projective-planar underlying scaffolds**, with no direct-edge restriction and with parallel packets allowed. Local inputs can be certified by the rooted gate or by the earlier width certificates. This class includes graphs that are neither projective-planar nor K₆⁻-minor-free.

## 1. The only rooted obstruction

Define R on vertices a,b,c,d,e,x,y. On the first five vertices put K₅ minus ab. Give x exactly the two neighbors a,c, and give y exactly the three neighbors b,d,e. Mark x and y, allowing the pair to be swapped. A rooted minor means disjoint connected branch sets, with u in the branch set for x and v for y (or vice versa).

**Theorem.** If P is a finite simple K₅-minor-free graph with nonadjacent marked ports u,v, then P+uv has a K₆⁻ minor **if and only if** P has this rooted minor R.

The reverse is immediate: add the root-to-root edge then contract it in the rooted model. Its merged branch is adjacent to all five core branches, and the one allowed missing edge is ab.

For the forward direction take a K₆⁻ branch model after adding uv. The new edge cannot be unused, since K₆⁻ itself contains a K₅. It cannot provide only an edge between two distinct branch sets either: removing that model contact leaves K₆ with at most two edges removed, which contains a K₅ minor. If the two missing edges share an endpoint, remove that endpoint; if they are disjoint, contract the edge joining one endpoint of each (its four neighbors then form a K₄). Thus the only possibility is that the added edge is needed **inside** a branch set. Removing it splits that set into two connected rooted pieces x,y containing u,v.

The other five branch sets must be K₅ minus one edge ab, or the minor already exists in P. Both a and b must attach to at least one split piece. They cannot attach to the same one: that piece then gives a two-edge joining route and recovers K₅ by contraction. Thus a attaches exclusively to x and b exclusively to y, up to naming. Neither x nor y can attach to all three of c,d,e, since together with its own endpoint a or b that would give a K₅. Every c,d,e attaches on at least one side. Select a side for each, dropping extra contacts: both sides must be used, so this gives a 1+2 split. If necessary interchange a with b and x with y, and rename c,d,e. This is precisely the rooted model R.

There really is an obstruction even at local treewidth three: K₅⁻ has bags {a,c,d,e}, {b,c,d,e}, and x,y can be added in bags with their cliques of neighbors. Thus R has treewidth three. Decorating every edge of R by keeping the edge and adding one private length-two path makes it Eulerian while preserving treewidth at most three and K₅-minor-freeness. Its root edge is absent, and adding that edge creates K₆⁻ by the theorem. Therefore “treewidth three” alone does not guarantee that this particular minor-exclusion test can certify a cap.

## 2. Degree-two cap vertices do not create high-minimum-degree minors

Suppose a simple graph has an edge uv and we add a new vertex w adjacent only to u,v. For any fixed minor M of minimum degree at least three, this operation preserves M-minor-freeness. In a model using w, its branch set cannot be just {w}, since it has only two possible contacts. If w is in a larger branch set, at least one of u,v is in it. Delete w from that branch. When both neighbors are in the same branch, edge uv preserves connectivity. When one is outside its branch, any contact to the outside neighbor can be replaced by uv. No other contact used w. This deletes the new vertex from the model, proving the assertion. Repetition is harmless.

Combine this with §1 and the [Fan–Xu theorem](https://www.sciencedirect.com/science/article/pii/S0012365X01002904) for simple Eulerian K₆⁻-minor-free or projective-planar graphs. For a K₅-minor-free packet with no rooted R, all the required caps are K₆⁻-minor-free: an odd-port packet uses either the added direct edge or a new length-two route; an even-port packet with no direct edge uses the triangle cap when the parity budget calls for it. If the edge is already present and a new path is needed, the rule in this section suffices. The uncapped even packet itself is also in Fan–Xu's class. Thus all local witnesses required by the compression exist.

In particular the rooted obstruction never occurs if the packet has treewidth at most two: adding one vertex u to every bag of a tree decomposition increases width by at most one and accommodates the new edge uv, so its completion has width at most three, excluding K₅. The same argument needs no width increase if the packet has a width-three decomposition with the two ports in a common bag. These local treewidth hypotheses, unlike bounded pathwidth, allow arbitrarily many branches of the decomposition tree. A packet with ports on a common disk face of a projective-plane embedding also has the needed certificates, by drawing the cap in that face.

## 3. Compress a projective or K₆⁻-minor-free scaffold

Use the supplied one- or two-path local witnesses in the [parallel bundle](https://github.com/eliottcassidy2000/math/commit/3d2029d21547e9cb8a5b4c95202baf6edfcb0807) argument (the whole actual graph must be simple and Eulerian, so at most one real direct edge belongs to each bundle). After bundling, an odd pair becomes a single edge, a cheap closed even pair is removed, and a remaining even pair has a direct edge and a private length-two route. If the two compressed routes lie in one cycle, that cycle is just the little triangle and the physical packet uses its closed witness. Otherwise lift the routes separately by the witnessed paths. This is [Nemenyi's closed fallback](https://github.com/eliottcassidy2000/math/commit/e8cdb07179e7050f581e95c5daab00572e036424), and the vertex budget is unchanged.

The compressed graph comes from the underlying simple scaffold by deleting edges and adding degree-two triangle vertices along existing edges. This preserves K₆⁻ exclusion by §2 and projective planarity by laying each new path next to its old edge in a narrow neighborhood. Fan–Xu applied to the compressed graph proves the Hajós bound for the full inflation, with all local caps certified as in §2 or by the earlier pathwidth witnesses. No reduction to a planar or pathwidth-five scaffold is required.

For scope, take K₆ in the projective plane and attach a large planar square grid at one hub. One explicit six-vertex projective triangulation uses triangles 012,013,024,035,045,125,134,145,234,235: links are cycles and Euler characteristic is one. The grid makes the scaffold pathwidth unbounded (its row–column crosses are connected, pairwise intersecting, and need at least one vertex per row or column in a hitting set; in any tree decomposition the touched bag subtrees have a common bag). Let a triangle of scaffold K₆ use direct odd packets and every other edge use an even triangle packet, except for one even edge. On that edge use K₃,₅ with a private length-two route added beside every edge, keeping each original edge and choosing two adjacent original vertices as ports. It is even and of treewidth three with a common-port bag: start with bags consisting of the size-three side and one other vertex, and add the private route in a triangle bag. The result still contains K₆ (all its real scaffold edges are present); it is not projective-planar, since its K₃,₅ subgraph has 15 edges on eight vertices, exceeding the projective bipartite Euler bound 2v−2=14. This illustrates why projective *scaffold* compression is not an application of Fan–Xu to the full graph. The K₆⁻-free-scaffold corollary alone need not produce graphs outside their original minor-free class.

## Marks, archive draws and next question

The compression preserves one distinct route per marked hub edge, with a stored local fallback. Its unmarked A000568 comparison can retain neither the required root-to-root edge status nor the rooted branch-set witness. In the ordered marked tournament encoding a single reversal may add the proposed edge, but it does not tell you where that edge is used in a minor model. The root mark is precisely what distinguishes the internal split from ordinary cross-branch deletion.

- [The trivariate Eulerian axis](https://github.com/eliottcassidy2000/math/commit/b13725734a499d5005bfcd7a2ee70a4da82b4ac0) separates a universal projection from a graph-dependent axis; here two packets with the same parity can have different rooted branch structures. No generating polynomial is used.
- [Residual hypergraph compression](https://github.com/eliottcassidy2000/math/commit/f9d08f0980049bf06e1072c6ad3ccee5a5265197) suggests checking exactly what supports a compressed object. Here the new edge is either inside a branch set, across two, or unused; each case has its own certificate.
- [Neutral simplex attachment audit](https://github.com/eliottcassidy2000/math/commit/798965f7a5473d860feec1135c7cf9a6f04ebe50) distinguishes harmless from obstructing attachments. Here the degree-two cap vertex is harmless for every min-degree-three minor, unlike the root edge itself.

The next question is how many rooted obstructions are genuinely bad for local *path profiles*, rather than only for this proof by K₆⁻ exclusion. This does not prove unrestricted Hajós.

## Exact replay (JavaScript function body)

```js
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+k+1])).flat();
const key=(i,j)=>i<j?i+','+j:j+','+i;
function shrink(n,E,u,v){
 const id=Array(n).fill(-1);let w=0;
 for(let i=0;i<n;i++)if(i!==v)id[i]=w++;
 if(u!==null)id[v]=id[u];
 const B=new Map();for(const [a,b] of E){
  const i=id[a],j=id[b];if(i>=0&&j>=0&&i!==j)B.set(key(i,j),[i,j]);
 }
 return [...B.values()];
}
function nearClique(n,E,k,missing){
 if(n===k)return E.length>=k*(k-1)/2-missing;
 for(let i=0;i<n;i++)if(nearClique(n-1,shrink(n,E,null,i),k,missing))return true;
 for(const [u,v] of E)if(nearClique(n-1,shrink(n,E,u,v),k,missing))return true;
 return false;
}
let splitChecks=0,qualifying=0,edgeDrops=0,decoration=0,embedding=0;
const B=pairs(5).filter(([i,j])=>i!==0||j!==1);
for(let k=0;k<3**5;k++){
 let z=k,sets=[[],[]];
 for(let i=0;i<5;i++){
  const x=z%3;z=Math.floor(z/3);
  if(x!==1)sets[0].push(i);if(x!==0)sets[1].push(i);
 }
 const E=B.concat(sets.flatMap((S,t)=>S.map(v=>[t+5,v])));
 const split=(sets.some(S=>S.includes(0)&&S.includes(1)))||
    sets.some(S=>S.length>=4&&([...S].filter(v=>v>=2).length===3)&&(S.includes(0)||S.includes(1)));
 if(nearClique(7,E,5,0)!==split)throw Error("split classification");
 if(!nearClique(7,E.concat([[5,6]]),6,1))throw Error("cap creates K6-minus");
 splitChecks++;if(!split)qualifying++;
}
const K6m=pairs(6).filter(([i,j])=>i!==0||j!==1);
for(let j=0;j<K6m.length;j++){
 if(!nearClique(6,K6m.filter((_,k)=>k!==j),5,0))throw Error("edge deletion");
 edgeDrops++;
}
let state=38199;
for(let n=3;n<=6;n++)for(let t=0;t<256;t++){
 state=(Math.imul(state,1664525)+1013904223)>>>0;
 const E=pairs(n).filter((_,i)=>state>>i&1);
 if(!E.length)continue;
 const [u,v]=E[t%E.length],F=E.concat([[u,n],[v,n]]);
 for(const [k,z] of [[5,0],[6,1]])if(k<=n+1){
  const before=n>=k&&nearClique(n,E,k,z),after=nearClique(n+1,F,k,z);
  if(before!==after)throw Error("triangle decoration");
  decoration++;
 }
}
const faces=["012","013","024","035","045","125","134","145","234","235"].map(s=>[...s].map(Number));
for(const [u,v] of pairs(6)){
 if(faces.filter(T=>T.includes(u)&&T.includes(v)).length!==2)throw Error("edge link");
 embedding++;
}
for(let u=0;u<6;u++){
 const around=faces.filter(T=>T.includes(u)).map(T=>T.filter(v=>v!==u));
 for(let v=0;v<6;v++)if(v!==u&&around.filter(E=>E.includes(v)).length!==2)throw Error("vertex link degree");
 const visited=new Set([u===0?1:0]);for(let k=0;k<5;k++)for(const [a,b] of around){
  if(visited.has(a)||visited.has(b)){visited.add(a);visited.add(b);}
 }
 if(visited.size!==5)throw Error("vertex link connected");embedding++;
}
return {splitChecks,qualifying,edgeDrops,decoration,embedding};
```
