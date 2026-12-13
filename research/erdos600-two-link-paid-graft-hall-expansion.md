# Erdős #600: a two-link expansion test for the first gap

Let F_b(n) be the maximum number of edges in a graph on n vertices in which every edge is in at least one and at most b triangles. The first gap in [Erdős #600](https://www.erdosproblems.com/600) asks whether F₂(n)−F₁(n) tends to infinity. The atlas's [one-spoke graft](https://github.com/eliottcassidy2000/abstract-structures/blob/4e55ed2fa255a2dd4b0b7883bc313974a507a839/abstract-concepts/erdos600-one-spoke-neighborhood-graft.md) preserves all old edges but cannot graft a proposed pair if an endpoint has too many old witnesses. [Hardy's repair](https://github.com/eliottcassidy2000/math/blob/cd4f99d7aeed256a2f4a1d4ca06571e57ca5b9f3/research/hardy_erdos600_repeated_witness_link_repair_20261213.md) deletes witnesses but starts with low-codegree endpoints. The following same-order repair can use both endpoints of a donor edge even when one has high codegree with the recipient. The topology comparison that motivates it is the atlas's [local versus global matching certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/b916018d3755fd178a3e2aca99aec1d76159ef73/abstract-concepts/farey-odd-link-parity-two-fano-registers.md); no fixed-host cyclic orientation result is used as an extremal theorem.

## Exact local transfer

Start with a graph G in which every edge lies in exactly one triangle. Take an ordered adjacent pair x,w and let x,w,v be its unique triangle. The links of x and w are matchings: each neighbor of either vertex has exactly one partner in that neighborhood, the unique third vertex on their shared edge. Remove the central triangle from these links. Let A be the remaining link pairs of x and B the remaining link pairs of w. Their endpoint sets are disjoint, since N(x)∩N(w)={v}. The old cross-edge panel of an A-pair and a B-pair is a matching: two neighbors from the same pair would give its internal edge an extra triangle.

Choose S⊆B and D⊆A. Erase the central triangle and the triangles rooted at x on the pairs D, deleting all three edges in each triangle. The old triangle partition is edge-disjoint; every surviving old edge therefore retains its unique original triangle. Insert both x-spokes for each B-pair in S. The exact gain is
```
2|S| − 3|D| − 3.
```
The repair is legal at cap two **if and only if** the old bipartite graph from endpoints of A∖D to endpoints of S is a matching (isolates allowed). Indeed, a new x-spoke already gains one page from its partner in S; it can have at most one more from a surviving old x-neighbor. A surviving old x-spoke retains its original page and can receive at most one new page from S. Every other old edge can receive at most one new page, necessarily in a triangle through x, and every new edge has at least its partner page. This accounts for all new triangles.

## A weighted Hall obstruction for every bounded-gap extremizer

Build the bipartite **pair-contact graph** with nodes A and B, joining a and b when any old cross edge meets both pairs. Denote the A-neighborhood of S by N(S). The strict variant D=N(S) always works and pays once for each touched *pair*, even if many individual new spokes had large codegree before deletion. Consequently, if G is extremal at cap one with adjacent gap g=F₂(n)−F₁(n), then for every ordered edge and every S⊆B,
```
2|S| ≤ 3|N(S)| + g + 3.
```
One symmetric statement follows by interchanging x and w. In particular one cannot concentrate infinitely many donor pairs on a bounded set of recipient pairs, even if all the donor endpoints that finish the support triangles have more than two witnesses. Across a disconnected pair-contact graph, the sum of its positive signed shortages (each maximized over donor subsets in that component) is also at most g+3, since those subsets can be taken together.

The largest shortage is a minimum-cut computation: give arcs from the source to B capacity 2, from A to the sink capacity 3, and from B to their contacts in A more than the total finite capacity. A cut retaining S on the source side must retain N(S), with minimum cost 2(|B|−|S|)+3|N(S)|. Equivalently, all but at most g+3 of two tokens per donor pair can be routed into three slots per recipient pair using their contacts. This is a necessary condition on a bounded-gap subsequence, not an argument that every extremizer fails it.

## A high-codegree control

Use central triangle x,w,v; at x attach two triangles on pairs (a₁,b₁),(a₂,b₂); at w attach m triangles on pairs (y_j,z_j). Also join each z_j to a₁ and to a₂, supporting each of these cross edges by its own private new triangle tip. There are no other edges. All edges have exactly one page: the links of x and w are the prescribed matchings, and a z_j cannot make an extra triangle with a₁,a₂ because those vertices are nonadjacent. Before repair, each y_j has just witness w for the missing x-spoke, while z_j has witnesses w,a₁,a₂ and is therefore ineligible at cap two for insertion without deletion. The eligible y_j have no donor pair internally. Nevertheless their combined donor pairs have just two contact pairs in A. Deleting the central triangle and the two recipient triangles frees both spokes of every donor pair and gains **2m−9** edges, on exactly the same vertex set.

This isolates a previously excluded high-codegree pattern. It leaves the general expansion case open; no Erdős #600 part is claimed solved. The [guarded allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) and [missed interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) cards suggest retaining which recipient pairs pay for each donor, not just marginal degree or witness counts.

## Exact small replay

Exhaust all simple graphs through six vertices with every edge in exactly one triangle, and all ordered edges and link-pair choices there. The independent direct recount checks the exact matching criterion and the edge balance in 2,430 cases. The high-codegree control in the proof is an arbitrary-size construction, not inferred from this census.

```js
const ok=(x,m)=>{if(!x)throw Error(m);};
const pc=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
const V=n=>Array.from({length:n},(_,i)=>i);
const pair=n=>V(n).flatMap(i=>V(n).slice(i+1).map(j=>[i,j]));
const add=(G,i,j)=>{G[i]|=1<<j;G[j]|=1<<i;};
const edge=(G,i,j)=>G[i]>>j&1;
const erase=(G,i,j)=>{G[i]&=~(1<<j);G[j]&=~(1<<i);};
const links=(G,x)=>pair(G.length).filter(([a,b])=>edge(G,x,a)&&edge(G,x,b)&&edge(G,a,b));
function replay(){
 let tests=0;
 for(let n=3;n<=6;n++){
  const E=pair(n);
  for(let mask=1;mask<1<<E.length;mask++){
   let G=new Uint32Array(n);
   E.forEach(([i,j],k)=>{if(mask>>k&1)add(G,i,j);});
   const old=E.filter(([i,j])=>edge(G,i,j));
   if(old.some(([i,j])=>pc(G[i]&G[j])!==1))continue;
   for(const e of old)for(const [x,w] of [e,[e[1],e[0]]]){
    const v=31-Math.clz32(G[x]&G[w]);
    const A=links(G,x).filter(z=>!z.includes(w)),B=links(G,w).filter(z=>!z.includes(x));
    for(let b=0;b<1<<B.length;b++)for(let a=0;a<1<<A.length;a++){
     const S=B.filter((_,i)=>b>>i&1),D=A.filter((_,i)=>a>>i&1),
           L=A.filter((_,i)=>!(a>>i&1)).flat(),R=S.flat();
     const safe=L.every(l=>R.filter(r=>edge(G,l,r)).length<=1)&&R.every(r=>L.filter(l=>edge(G,l,r)).length<=1);
     const T=G.slice();
     for(const [i,j] of [[x,w],[x,v],[w,v],...D.flatMap(([i,j])=>[[x,i],[x,j],[i,j]])])erase(T,i,j);
     R.forEach(y=>add(T,x,y));
     const now=E.filter(([i,j])=>edge(T,i,j));
     ok(now.length===old.length-3-3*D.length+2*S.length,'edge balance');
     ok(now.every(([i,j])=>{const k=pc(T[i]&T[j]);return k>=1&&k<=2})===safe,'exact feasibility');
     tests++;
    }
   }
  }
 }
 console.log({tests});
}
replay();
```
