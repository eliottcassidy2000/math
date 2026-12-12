# The exact matching repair for cap one, and its prism obstruction

This sharpens the same-order matching certificates of [Kaczynski](https://github.com/eliottcassidy2000/math/blob/a17e205446eab2510d1c6936d9303d27d111c048/05-knowledge/results/kaczynski_erdos600_full_multiplicative_blocks_20261212.md) and [Euler](https://github.com/eliottcassidy2000/math/blob/8d0c48d3c0f8a0bad44f3101a2005dc265421d74/05-knowledge/results/euler_erdos_1033_600_marked_book_ledger_matching_20261212.md). It does not prove Erdős #600.

## Exact capacity of one prescribed matching

Let G be a simple graph with each edge in exactly one triangle. Fix a matching M of nonedges, each with old codegree one or two. Write B for the conflict graph on M. Two pairs conflict exactly when their off-diagonal 2×2 binary adjacency block has at least three ones: a conflict means that some old edge between the pairs would be used once by each of the two inserted edges. There are no triangles using two new edges because M is a matching. Every old edge is saturated at cap one, so a subset is insertable at cap two **if and only if** it is independent in B. A conflicting pair contributes at least one distinct old common neighbor of the other pair, so B has maximum degree two.

It follows that the exact number of allowed insertions in M is
`(|M| + number of odd-order path components − number of odd cycle components)/2`,
where an isolated vertex counts as an odd-order path. Find an optimal subset by alternating along each component, dropping one vertex first on an odd cycle if necessary. Maximizing over M gives the exact optimum among *matching* insertions. It does not optimize general insertions.

## The local obstruction is an induced triangular prism

A conflict triangle is an isolated component of B. Consider its three pairs of endpoints, each binary. Each of the three pair-to-pair blocks is missing at most one edge. Each missing edge forbids two of the eight triples. If there are at most two missing edges and at least one block is incomplete, at least four triples remain, but cap one allows at most three, since the incomplete block has only three edges. If all blocks are complete, eight triples share edges. Thus there are exactly three missing edges and at least two triangles.

There cannot be three surviving triangles: their pair projections must be injective by cap one. In each part, its three projected bits have multiplicities two and one. In each two-part projection the missing pair must then join the two minority bits, since each majority bit already appears with both choices in the other part. Those three forbidden minority-minority pairs would leave *four* triangles (zero or one minority bits), a contradiction.

So exactly two triangles survive. The three forbidden two-element sets of triples must be disjoint. At each part the two missing edges therefore use opposite endpoints. Every endpoint has degree three on the six vertices. The two surviving triangles cannot share a vertex: they would share an edge or force degree at least four there. Their six remaining half-edges form a perfect matching between the triangles. This is exactly an induced triangular prism, with the three marked nonedges joining opposite-side nonneighbors. Conversely, in an induced prism the three nonedges of this marked form arise by either derangement relative to the matching connecting the triangles. Each proposed pair already has two common neighbors on the prism; if it has no further common neighbors, the three form a conflict triangle. The qualification matters in the converse.

## Sharp bounds and realization

For any prescribed M, the guaranteed fraction is 1/3, and it improves sharply to 2/5 if no conflict triangle occurs, in particular on an induced-prism-free host. Path components have capacity at least one half, and among cycles of length at least four the worst fraction is 2/5 at length five. For a more granular bound, if t is the number of conflict triangle components, the exact optimum is at least `t + (2/5)(|M|−3t)`.

Every path and every cycle of length at least three occurs as an entire conflict graph of a prescribed matching in a cap-one host. Use one nonedge pair `(i,0),(i,1)` per vertex, connect consecutive pairs by all cross edges except `(i,0)—(i+1,1)`, and take indices cyclically for a cycle. For paths and cycles of length ≥4 the old endpoint graph has no triangle. For the three-cycle, the only old triangles on the endpoints are the two constant triples (a cyclic binary word with no transition 0→1 is constant). Attach a fresh degree-two vertex to the ends of each old edge not yet in a triangle. This completes every old edge to a unique triangle without creating new common neighbors for a marked pair. The isolated marked pair is realized by two triangles sharing just their one common neighbor, with a marked endpoint in each triangle. Disjoint union realizes all maximum-degree-two graphs. The five-cycle construction is induced-prism-free: fresh vertices have degree two and the endpoint graph is triangle-free.

The six-vertex prism plus degree-two completions, and the five-cycle construction, make the respective constants sharp for prescribed matchings. These are not asserted to be **extremizers**. The outstanding same-order question is still whether an extremizer forces large matchings of low-codegree nonedges, or some other repair when those matchings are small.

## Replay

JavaScript (Node, no dependencies). Enumerates all 4,096 endpoint masks and checks 16,374 subsets across the 22 representative path/cycle constructions through size 12. The eight accepted marked triangle masks are endpoint relabelings of the same prism.

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
const pair=(a,b)=>a<b?a+':'+b:b+':'+a;
const b=(i,j)=>[2*i,2*i+1].flatMap(a=>[2*j,2*j+1].map(c=>[a,c]));
const book=(G,n,a,c)=>{let t=0; for(let w=0;w<n;w++)if(G.has(pair(a,w))&&G.has(pair(c,w)))t++;return t};
const stats=(G,n)=>[...G].map(e=>book(G,n,...e.split(':').map(Number)));
const B=[...b(0,1),...b(1,2),...b(0,2)];
let prism=0;
for(let h=0;h<4096;h++){
 const G=new Set(B.filter((_,i)=>((h>>i)&1)).map(([a,c])=>pair(a,c)));
 if([0,4,8].some(k=>B.slice(k,k+4).filter(([a,c])=>G.has(pair(a,c))).length<3)||stats(G,6).some(s=>s>1)) continue;
 prism++;
 const rows=[];for(let a=0;a<2;a++)for(let c=2;c<4;c++)for(let d=4;d<6;d++)
 if([[a,c],[c,d],[d,a]].every(([u,v])=>G.has(pair(u,v))))rows.push([a,c,d]);
 assert(G.size===9&&rows.length===2&&new Set(rows.flat()).size===6,'prism');
}
assert(prism===8,'number of marked prisms');
let subsets=0, constructions=0;
for(let n=1;n<=12;n++)for(let closed=0;closed<=+(n>=3);closed++){
 const G=new Set();let N=2*n;
 for(let i=0;i<n-1+closed;i++){
  const j=(i+1)%n;for(const [u,v] of b(i,j))if(u!==2*i||v!==2*j+1)G.add(pair(u,v));
 }
 if(n===1){G.add(pair(0,N));G.add(pair(1,N++));}
 for(const e of [...G]){
  const [a,c]=e.split(':').map(Number);
  if(!book(G,N,a,c)){G.add(pair(a,N));G.add(pair(c,N++));}
 }
 assert(stats(G,N).every(x=>x===1),'cap-one input');
 for(let i=0;i<n;i++)assert(book(G,N,2*i,2*i+1)===(n===1?1:closed||i>0&&i<n-1?2:1),'candidate codegree');
 let opt=0;
 for(let m=0;m<(1<<n);m++){
  const H=new Set(G);let independent=true,k=0;for(let i=0;i<n;i++)if((m>>i)&1){
    k++;H.add(pair(2*i,2*i+1));
    if((i+1<n||closed)&&((m>>((i+1)%n))&1))independent=false;
  }
  assert(stats(H,N).every(x=>x<=2)===independent,'exact criterion');
  if(independent)opt=Math.max(opt,k);subsets++;
 }
 assert(opt===(closed?Math.floor(n/2):Math.ceil(n/2)),'opt');constructions++;
}
console.log({prism,constructions,subsets});
```
