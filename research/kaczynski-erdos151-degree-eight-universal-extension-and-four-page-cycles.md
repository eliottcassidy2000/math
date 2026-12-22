# Erdős 151: degree-eight universal extension, two forbidden link families, four-page cycles
2026-12-22. This is a local finite classification plus a global reduction on graphs of arbitrary order. It is not a complete degree-eight proof. It complements [Shannon's one-defect ordered-link forest](https://github.com/eliottcassidy2000/math/blob/8e98eb68385c5a1d363f5cfc7a27d78882bfc743/research/shannon-erdos151-ordered-link-frustration-forest-unbounded-pages.md) and our [tight leaf page-budget theorem](https://github.com/eliottcassidy2000/math/blob/52ff1176d9bbf564eba87a4b653ed12400f99bca/research/kaczynski-erdos151-tight-leaf-page-budget-and-charge-circuits.md).

## Universal extension
A graph L is called universally extensible if for every edge bit coloring c of L there is a vertex bit coloring b satisfying ¬(b(u)=b(v)=c(uv)) on each edge. This condition exactly permits adding back a deleted vertex v in a graph-edge NAE triangle coloring, with L the link of v and b the colors of the edges from v. Every bipartite L has the property. The property is hereditary under arbitrary subgraphs, because an arbitrary coloring of a subgraph can be extended to the larger graph's edges then restricted back.

**Exact finite theorem:** a triangle-free graph L on at most eight vertices fails universal extension precisely if it contains one of these three subdivision types:
1. K4 with two opposite edges replaced by length-three paths and the other four edges unchanged.
2. K4 with the four edges of a 4-cycle replaced by length-two paths and the remaining two edges unchanged.
3. Two hubs connected by four internally disjoint paths of lengths 2,2,3,3.

These all have eight vertices and ten edges. A path with prescribed edge colors reduces to one forbidden endpoint pair when its colors alternate (the forbidden pair is literally the two endpoint edge colors), and to no restriction otherwise. For type 3 the two even paths can forbid the two unequal pairs, and the two odd paths the two equal pairs; exactly four edge colorings are bad (two orders in each family). This is a direct 2-SAT seam, not a cycle-edge-count analogy. The two K4 subdivisions each have six bad colorings by exact evaluation. One can check the finite census below without any SAT solver.

## Global consequence
Take any K4-free graph of maximum degree eight. Repeatedly delete vertices whose links are universally extensible; extend the edge coloring in reverse order. If the core is nonempty, every vertex has degree eight (all three minimal obstructions use eight vertices) and every link is a subgraph of one of two explicit maximal eight-vertex nonuniversally extensible graphs. The first is Wagner's cubic graph M8. The second has two nonadjacent degree-four vertices p,q; two common degree-two neighbors x,y; two additional neighbors a,b of p and c,d of q; and all four cross edges between {a,b} and {c,d}. It contains the four-path obstruction with either perfect matching on these four cross edges. No other maximal nonbipartite extension fails.

In particular the core has no edge with five or more triangle pages. If a vertex is incident to a four-page edge, its link cannot lie in the cubic M8 case; it must contain the four-path obstruction in the second chart (the two K4 obstructions have degree-three hubs and do not occur in the second chart, as the deletion census checks). Thus both degree-four vertices of that chart occur with their full four edges, and there are exactly two four-page incident edges at that original vertex. The graph of four-page edges on its nonisolated vertices is a disjoint union of cycles. At each vertex on such a cycle the two four-page neighbors are nonadjacent and share exactly two light two-page neighbors in the link; each of the remaining four neighbors lies on one of the two paired arms and the cross edges include a perfect matching. This strips degree-eight counterexamples down to an explicit global cycle network. If no four-page edges remain, Shannon/Hadamard's three-page theorem solves the core. It remains to handle those cycles; one must not assume that all their local shared-light sets agree.

## Exact replay
For maximal triangle-free nonbipartite links, choose a shortest odd cycle (length five or seven) and name it cyclically. It is induced. Each remaining vertex has an independent neighbor subset of the cycle; enumerate all such subsets and all edges among the at most three remaining vertices. Reject triangles, and reject any graph with an addable edge whose endpoints lack a common neighbor. Every triangle-free nonbipartite link is contained in a maximal one on eight vertices, padding with isolated vertices first. We quotient only by dihedral permutations of the named cycle and permutations of the remaining vertices; the six chart keys need not be treated as distinct unlabeled graphs. For each chart, a vertex-bit assignment permits exactly a subcube of edge colorings: crossing bits are free, a noncrossing edge is forced opposite the common vertex color. The complement of their union is the exact set of bad edge colorings.

To find minimal supports, an edge can be deleted from a bad coloring when BOTH full-color extensions in its erased bit are bad. This equivalence is exact: a satisfying vertex assignment on the smaller support can always be extended to a compatible color on the newly added edge. Repeat deletion until no support can be made smaller. The two maximal bad charts have respectively 78 and 48 bad masks; their minimal supports number six and two, all with ten edges. The six supports from Wagner consist of four of type 1 and two of type 2 (each six bad masks), and the two from the second graph are type 3 (four bad masks). The following integer replay is self-contained.

```js
const n=8,pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
let charts=new Set();
for(const k of [5,7]){
 const cyc=(1<<k)-1,sets=[];for(let s=0;s<(1<<k);s++)if(!(s&((s<<1)|(s>>(k-1)))&cyc))sets.push(s);
 let perms=[];function rec(a,rem){if(!rem.length){perms.push(a);return}for(let x of rem)rec([...a,x],rem.filter(y=>y!==x))}
 rec([],Array.from({length:n-k},(_,j)=>j+k));const m=n-k;
 function test(S,mask){let A=new Int32Array(n);function add(i,j){A[i]|=1<<j;A[j]|=1<<i}
  for(let i=0;i<k;i++)add(i,(i+1)%k);for(let t=0;t<m;t++)for(let i=0;i<k;i++)if(S[t]>>i&1)add(i,k+t);
  let q=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++,q++)if(mask>>q&1){if(S[i]&S[j])return;add(k+i,k+j)}
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(A[i]>>j&1){if(A[i]&A[j])return}else if(!(A[i]&A[j]))return}
  let best=2**28;for(let a=0;a<k;a++)for(let d of [1,-1])for(let pp of perms){let p=Array.from({length:k},(_,i)=>(a+d*i+k)%k).concat(pp);let w=0;for(let t=0;t<pairs.length;t++){let[i,j]=pairs[t];if(A[p[i]]>>p[j]&1)w|=1<<t}best=Math.min(best,w)}charts.add(best)}
 function go(S){if(S.length===m){for(let q=0;q<1<<(m*(m-1)/2);q++)test(S,q);return}for(let a of sets)go([...S,a])}go([]);
}
let result=[];
for(let g of charts){
 let E=pairs.filter((_,i)=>g>>i&1),m=E.length,N=1<<m,ok=new Uint8Array(N);
 for(let s=0;s<256;s++){let free=0,one=0;for(let j=0;j<m;j++){let [u,v]=E[j],a=s>>u&1,b=s>>v&1;if(a!==b)free|=1<<j;else if(!a)one|=1<<j}
  for(let t=free;;t=(t-1)&free){ok[one|t]=1;if(!t)break}}
 let bad=Array.from(ok).flatMap((x,i)=>x?[]:[i]);if(!bad.length)continue;
 let states=new Map([[N-1,new Set(bad)]]),minimal=[];
 while(states.size){let next=new Map();for(let[support,words] of states){let extend=false;for(let t=support;t;t&=t-1){let bit=t&-t,w=new Set([...words].filter(x=>!(x&bit)&&words.has(x|bit)));if(w.size){extend=true;next.set(support^bit,w)}}
  if(!extend){let es=E.filter((_,j)=>support>>j&1),A=Array.from({length:8},()=>[]);for(let[u,v]of es){A[u].push(v);A[v].push(u)}
   let hub=A.map((a,i)=>a.length>2?i:-1).filter(i=>i>=0),P=[];for(let u of hub)for(let v of A[u]){let p=[u,v],a=u,b=v;while(A[b].length===2){let z=A[b].find(x=>x!==a);p.push(z);a=b;b=z}if(u<b)P.push(p)}
   minimal.push({edges:es.length,bad:words.size,hubs:hub.length,paths:P.map(p=>[p[0],p.at(-1),p.length-1])})
  }}states=next}
 result.push({g,E,bad:bad.length,minimal})
}
if(charts.size!==6||result.length!==2)throw Error('chart count');
console.log(JSON.stringify(result,null,2));
```

## Three historical transfers
* [Erdős 23 mixed path subdivision cut theorem](https://github.com/eliottcassidy2000/math/commit/6ce41da34059919a02a4f13ef718530817079908) compiles paths to two hub parity costs. Here a colored path compiles to one forbidden endpoint assignment or none; the four paths fill exactly four assignments.
* [Moore trade distance by two theta banks](https://github.com/eliottcassidy2000/math/commit/615035caec1c2d3554c6c89b51eed206fc6037a3) keeps internally disjoint paths instead of counting raw overlaps. The new degree-eight chart has a literal four-path bank and its two even and two odd paths have distinct ports.
* [Binary Mondrian substitutions reduce to 2-SAT](https://github.com/eliottcassidy2000/math/commit/cd5cdc658bcba60b6451dd23d4ef8188309642bd) isolates binary local exclusions without carrying hidden multiway contacts. In the present star extension, the pair exclusion is exact, so the minimal bad-support classification is a genuine small 2-SAT obstruction.

Next: analyze the global cycles of four-page edges, especially the two light shared neighbors of each consecutive pair of edges along a cycle. They may permit a simultaneous cycle repair not visible in either the local extension or separate Hall test.
