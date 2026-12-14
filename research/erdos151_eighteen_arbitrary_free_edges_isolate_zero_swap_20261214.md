# Eighteen arbitrary free edges at order 40 via a zero-contact swap

**Theorem.** If G has maximum degree 9, n≥40, and at most 18 free edges (edges in no triangle), it has a safe ten-set, meaning ten vertices containing no ambient maximal clique of size at least two. There is no placement or regularity condition. This is a local exchange, not necessarily a one-site extension of a whole neighborhood, and it does not solve [Erdős #151](https://www.erdosproblems.com/151).

Use [Riemann's 17-edge ledger](https://github.com/eliottcassidy2000/math/commit/2a5902f1935efde8782b8ae0fbcf699c25d22e8e) and [Erdős's common-extender grouping](https://github.com/eliottcassidy2000/math/commit/99366aefd010ee3d95a85ca772a9036fe20b6bad). In the case where no maximum-degree vertex touches any free edge, the latter already permits 27. Otherwise pick a marked degree-nine center v; keep any 30 of its exterior vertices for the ledger. Let j count the isolated sites in N(v), T the remaining m=9−j sites, e the number of link edges on T, b the number of exterior vertices with a free edge to N(v), and z,s the numbers of such exceptions seeing zero and one vertex of T. All adjacency and maximality are in the ambient graph.

Assume there is no safe ten-set. Every ordinary exterior vertex (one without a free edge into N(v)) must see a link edge, since otherwise it would safely extend the full neighborhood. Write C for the number of clean ordinary exterior vertices, those with exactly two T-neighbors. Each sees the endpoints of a link edge. As in Riemann's ledger, with k the global free-edge budget, all profiles must obey
```
b≤k−j,   z≤j²,   s≤(j+1)m,
2e≤8m−60+2z+s,
90−b−2z−s−8m+2e≤C≤30−b,
C≤(j+1)e−ceil(s/2),
z>0 implies C≤je+8.
```
The last inequality follows because a fixed zero outsider must see at least one visitor in each bucket with j+1 clean visitors, or it could join that bucket in the swap; those buckets are disjoint and it uses at least one of its nine contacts on an isolate. No global graph census is used here.

## Two stronger constraints

**Group by an endpoint, not just an edge.** For a∈T, collect all clean visitors whose edge uses a together with all exceptions whose only T-neighbor is a. If there are j+2, remove the j isolates and a, then add those visitors. Every clique containing a visitor extends by a: all new visitors are adjacent to a, and any retained site adjacent to a visitor is the other endpoint of its edge and is adjacent to a. Old cliques extend by v. Hence each endpoint has at most j+1 such visitors, giving 2C+s≤(j+1)m.

**Zero promotion while preserving independence.** A simple exception, one with one T-neighbor, is good if its edge to that neighbor is free; write g for the number of good simple exceptions. Every other simple exception has a free edge to an isolate and a nonfree edge to T. Along with the zero exceptions, assign these to any isolate they see by a free edge. Each group is independent, since two members meeting one another would put an assigned free edge in a triangle. Joined to T alone, each member has at most one neighbor in T, with that edge nonfree. Thus any group of j+1 would produce a safe ten-set, and z+s−g≤j².

Choose a marked free edge for each of the b distinct exceptions; together with the j free edges at v these are j+b distinct free edges. If z>k−j−b, at least one zero exception y has no free edge to any clean or good-simple visitor. Indeed such an edge would be unaccounted for and has exactly one zero endpoint, so the leftover budget cannot spoil them all.

For a link edge ac, the clean visitors assigned to it are independent: if two were adjacent, the only triangle that either could create in N(v) plus that visitor, namely its triangle with a,c, would not be maximal. Its contacts into N(v) are not free. Thus that visitor alone would give a safe extension. Also, any two good-simple visitors at a, or any good-simple at a and a clean visitor of ac, cannot be adjacent because they share a with a free incident edge. So the pool consisting of the clean bucket of ac and the good-simple visitors at a is independent. If it has j+1 members, remove the j isolates and a, and add that pool plus y. Cliques through pool vertices but not y extend by a, while a clique through y contains at most one pool vertex (their pool is independent, and y has no T-neighbors); that edge, when present, is nonfree. Thus the swap is safe. The same holds using c. Summing c_ac+max(g_a,g_c)≤j over link edges gives
```
z>k−j−b  implies  C≤je−ceil(max(0,s+z−j²)/2).
```
This is why using only the number of zero outsiders undercounts the exchange: isolate-marked simple visitors also pay into the same independent groups.

## Exact empty profile set

```js

function configs(k){
const out=[];
for(let j=1;j<=9;j++){const m=9-j;if(m===1)continue;
for(let b=0;b<=k-j;b++)for(let z=0;z<=Math.min(b,j*j);z++)for(let s=0;s<=Math.min(b-z,(j+1)*m);s++)for(let e=Math.ceil(m/2);e<=m*(m-1)/2;e++){
 if(2*e>8*m-60+2*z+s)continue;
 const lo=Math.max(0,90-b-2*z-s-8*m+2*e);
 let hi=Math.min(30-b,(j+1)*e-Math.ceil(s/2),Math.floor(((j+1)*m-s)/2));
 if(z>0)hi=Math.min(hi,j*e+Math.min(8,Math.floor((8+k-j-b)/2)));
 if(z>k-j-b)hi=Math.min(hi,j*e-Math.ceil(Math.max(0,s+z-j*j)/2));
 for(let C=lo;C<=hi;C++)out.push([j,b,z,s,e,C,8*m-2*e-2*C-s]);
}}return out;}

if(configs(18).length!==0)throw Error("18-edge profile survived");
```
The code is the displayed inequalities, with minimum link degree one, and does not add any assumptions on actual graph edges. This closes the marked case. The unmarked case remains the previously established 27-edge result, not an improvement claimed here.
