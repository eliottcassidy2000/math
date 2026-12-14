# One-wrong-cell modular spectral repair: a sharp infinite family

The [mod-2 clean repair theorem](https://github.com/eliottcassidy2000/math/commit/5501951dd8b99bb3963cbab5b9ca5097a7d1a1cc) identifies every possible indistinguishable difference as an additive binary matrix a_i+b_j with equal label parities. The [noisy cyclic cut read](https://github.com/eliottcassidy2000/math/commit/ac07cad0b08561f2513aad2d78502f1e4d359fe0) suggests turning mark distance into a cut condition, but here **all even cuts** matter, not just intervals in a known cycle.

**Theorem.** For binary n×n boards with n=10k, k≥1, after the intact full registered spectrum modulo two, the minimum number of fixed marked cell reads guaranteeing recovery with one wrong answer is exactly 24k+1. Reading a cell more than once is permitted in the lower bound, but is unnecessary in the construction. This does not address adaptive noisy reads.

## The criterion

Take the bipartite graph of marked cells, with n row and n column vertices. Two spectral twins differ on the crossing edge reads of the subset whose row and column labels are 1. Its size is even, by the equal parity condition. Every nontrivial even cut occurs as a potential difference in some fiber by the clean theorem. Hence the exact requirement is that every proper nonempty even vertex subset have at least three crossing edges. Repeated queries are parallel edges. If the minimum is three, two erroneous answers are not claimed correctable.

## Lower bound

Put V=20k and suppose the graph has m≤24k edges. Every two vertices form a proper even subset, so:
- At most one vertex has degree at most one.
- If a degree-zero vertex exists, all others have degree at least three, exceeding the edge budget.
- Vertices of degree at most two form an independent set. A leaf's neighbor has degree at least four, since the two-vertex cut subtracts twice their common edge multiplicity.

Let x be the number of degree-two vertices and a be the number of leaves, now 0 or 1. Degree sum gives 2m≥3V−x−a: when a=1 its degree-four neighbor compensates one degree of the leaf deficit. Independence gives m≥2x+a.

If a=0, these inequalities force m=24k and x=12k; every edge joins a high vertex to a degree-two vertex. Such a graph is disconnected: high row vertices and low column vertices form one group, high column vertices and low row vertices form the other. Both groups are nonempty since otherwise one whole bipartition side would be high, but there are only 8k high vertices. Disconnectedness is impossible here. An even-sized component already gives a zero cut; at least four odd components give an even union; and if there are exactly two odd components, a degree-two vertex together with the entire *other* component is an even subset with only two crossing edges.

If a=1, the two inequalities force m=24k and x=12k−1. There is exactly one edge between high vertices, all of degree three except for the leaf's degree-four neighbor. The graph must again be connected by the same component argument (any degree-two vertex suffices). Thus the one high-high edge is the sole bridge between the two high/low groups. Call the leaf a column vertex after interchanging sides if necessary. Let h_R,h_C be the numbers of high row and column vertices. The group with high row vertices contains the leaf and  n−h_C−1 degree-two column vertices. The internal edge counts on its two shores give 3h_R=2n−2h_C−1 (the bridge cancels the extra degree at the leaf's neighbor). The other group gives 3h_C−1=2n−2h_R. Thus h_R−h_C=−2. The first group has h_R+n−h_C=n−2 vertices, an even set with just one crossing edge. This contradiction proves m≥24k+1.

## Construction

Start with the cubic prism on two (4k+1)-cycles joined by their vertical matching. Partition its vertices into the two sets G and H, where G takes 2k consecutive vertical pairs and one vertex of the next pair. Both sets have 4k+1 vertices, with exactly five prism edges between them (four horizontal, one vertical). Subdivide each edge internal to G or H once, putting its new vertex into the opposite bipartition shore. Each group has 6k−1 internal edges, so the bipartite graph has 10k vertices on a shore and 5+4(6k−1)=24k+1 edges, with no parallel marks.

Every cut separating original prism vertices crosses at least three edges. To see this in the prism, splitting both horizontal cycles costs at least four horizontal edges; splitting just one costs at least two horizontal edges and one vertical edge; putting the two unsplit cycles on opposite sides costs 4k+1 vertical edges. Subdivision cannot lower the number separating old vertices. A cut which does not separate original vertices consists, up to complement, solely of subdivision vertices. If it is even and nonempty then it contains at least two subdivision vertices, which cost four crossing edges. Thus the required even-cut distance is at least three.

## Replay

The deletion check verifies after every deletion of at most two edges that there is no component union of even proper size, at n=10,20,…,80.
```js
for(let k=1;k<=8;k++){
 const h=4*k+1,N=20*k,S=new Set();
 for(let j=0;j<2*k;j++){S.add(j);S.add(h+j);}S.add(2*k);
 const base=[];
 for(let j=0;j<h;j++)base.push([j,(j+1)%h],[h+j,h+(j+1)%h],[j,h+j]);
 const E=[],color=Array.from({length:2*h},(_,i)=>Number(S.has(i)));
 for(const [u,v] of base){
  if(color[u]!==color[v])E.push([u,v]);
  else {const a=color.length;color.push(1-color[u]);E.push([u,a],[a,v]);}
 }
 if(color.length!==N||color.reduce((a,b)=>a+b)!==N/2||E.length!==24*k+1||
    E.some(([u,v])=>color[u]===color[v]))throw Error("wrong bank");
 for(let i=-1;i<E.length;i++)for(let j=i+1;j<=E.length;j++){
  const p=Array.from({length:N},(_,z)=>z);
  function find(x){while(x!==p[x])x=p[x];return x;}
  E.forEach(([u,v],h)=>{if(h!==i&&h!==j)p[find(u)]=find(v);});
  const sz=new Map;
  for(let u=0;u<N;u++){const a=find(u);sz.set(a,(sz.get(a)||0)+1);}
  if(sz.size!==1&&(sz.size!==2||[...sz.values()].some(a=>a%2===0)))throw Error("short even cut");
 }
}
```
