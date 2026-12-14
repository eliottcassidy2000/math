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

## Two disjoint pools raise the arbitrary bound to twenty

The earlier eighteen-edge result is included in the following stronger statement: **at most 20 arbitrarily placed free edges still suffice**. Keep q=k−j−b for the number of free edges not yet accounted for.

* **Full zero group plus a clean pair.** Assign zero exceptions to isolates. Each group has size ≤j, so there are at least A=max(0,z−j(j−1)) groups of exactly j zero vertices. Each clean edge bucket has size ≤j+1, so at least B=max(0,ceil((C−e)/j)) buckets have a pair of visitors. Select two per such bucket. For every group/bucket pair, remove the j isolates and one endpoint of the bucket's link edge; add the j zero vertices and the two clean visitors. The zero group and clean pair are independent on their own. No triangle can meet a zero vertex: it has no T-neighbors, the clean pair is independent and the zero group is independent. Thus it is safe if no unaccounted free edge joins the two chosen groups; all cliques through the clean pair alone still extend by the omitted endpoint. An unaccounted edge can spoil at most one group/bucket pair because the groups and the buckets in this transversal are respectively disjoint. Therefore AB>q suffices.
* **Two good simple groups.** For a∈T take the good simple visitors whose sole T-neighbor is a and whose edge to it is free. Each such group is independent, has size at most j+1, and different groups are disjoint. When two groups together contain j+3 vertices, remove their two parents and the j isolates. Add j+3 visitors from those groups. They have no retained T-neighbors and induce a bipartite graph, so without any free edge among the additions the swap is safe. Choose a fixed set of visitors from each qualifying pair. A free edge between the groups must be unaccounted for and can spoil at most one such pair, no matter which subsets were chosen. Thus more than q qualifying pairs suffices.

As before at least g=max(0,s+z−j²) good simple visitors exist. Trim to any g of them, and enumerate the nondecreasing sorted group sizes from zero to j+1 over m sites with that sum. This gives a lower bound for qualifying pairs without inspecting the host graph. At k=20 the first ledger has 47 profiles, and the two tests eliminate them all. At k=21 five profiles remain; the certificate does not prove the statement there.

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

function goodSitePairs(m, j, g){
 let best=Infinity;
 function step(seq, r, last){
  if(seq.length===m){if(!r){let v=0;for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)if(seq[a]+seq[b]>=j+3)v++;best=Math.min(best,v);}return;}
  for(let x=last;x<=j+1&&x<=r&&x*(m-seq.length)<=r;x++)step([...seq,x],r-x,x);
 }
 step([],g,0);return best;
}
function tight(k){
 const before=configs(k);
 return before.filter(([j,b,z,s,e,C])=>{
  const q=k-j-b,m=9-j,numFull=Math.max(0,z-j*(j-1));
  const numRich=Math.max(0,Math.ceil((C-e)/j));
  if(numFull*numRich>q)return false;
  const g=Math.max(0,s+z-j*j);
  return goodSitePairs(m,j,g)<=q;
 });
}
const output=[18,19,20,21].map(k=>[k,configs(k).length,tight(k).length]);
if(JSON.stringify(output)!=="[[18,0,0],[19,7,0],[20,47,0],[21,171,5]]")throw Error("swap profile");
```

Historical mechanisms: the [March disjoint packing audit](https://github.com/eliottcassidy2000/math/commit/25965fe8d4e374befb84ea01ae69fc9adf5481d1) suggests using disjoint buckets so one obstruction cannot be charged twice; [July root projection](https://github.com/eliottcassidy2000/math/commit/5872bcf1cb0d49d50ab7383cf38b161b554d4913) suggests separating the zero and one-contact fibers before discarding the rest of the register; the [November physical half-swap audit](https://github.com/eliottcassidy2000/math/commit/1bfa664c81b0d64aec5c35e8aa86df224de8acb2) asks which actual move survives a change of representation. Here the physical swap preserves ambient maximality without deleting any edge from the host.

## A third disjoint pool test reaches twenty-one

**At most 21 arbitrarily placed free edges suffice** under the same graph hypotheses. In addition to the previous two pool tests, pair a full zero group of j visitors with any site having at least two good simple visitors. Choose two from that site; remove its parent and the j isolates and add those j+2 vertices. Neither selected set has a retained T-contact and both are independent, so only a free edge between the selected groups could obstruct safety. Each such edge is unaccounted for and blocks at most one pair because each visitor is in only one of the groups used. There are at least max(0,ceil((g−m)/j)) sites with two good visitors: the first good visitor at each of m sites accounts for at most m, and any site with extras accounts for at most j extra. Multiplying by the earlier lower bound for full zero groups gives the new test.

There is also a stronger endpoint constraint when z>q. The per-edge zero-promotion argument gives c_ac≤j for every clean bucket. At a site of maximum link degree ℓ, the combined clean load over its ℓ incident buckets is at most j+1. Hence C≤j(e−ℓ)+j+1; use ℓ≥ceil(2e/m) without specifying the host. With both refinements, the 125 remaining numerical profiles at k=21 all fail. At k=22 there are nine surviving numerical profiles, not counterexample graphs.

```js

function configs(k){
const out=[];
for(let j=1;j<=9;j++){const m=9-j;if(m===1)continue;
for(let b=0;b<=k-j;b++)for(let z=0;z<=Math.min(b,j*j);z++)for(let s=0;s<=Math.min(b-z,(j+1)*m);s++)for(let e=Math.ceil(m/2);e<=m*(m-1)/2;e++){
 if(2*e>8*m-60+2*z+s)continue;
 const lo=Math.max(0,90-b-2*z-s-8*m+2*e);
 let hi=Math.min(30-b,(j+1)*e-Math.ceil(s/2),Math.floor(((j+1)*m-s)/2));
 if(z>0)hi=Math.min(hi,j*e+Math.min(8,Math.floor((8+k-j-b)/2)));
 if(z>k-j-b){
  const maxdegMin=m?Math.ceil(2*e/m):0;
  hi=Math.min(hi,j*e-Math.ceil(Math.max(0,s+z-j*j)/2));
  if(maxdegMin>0)hi=Math.min(hi,j*(e-maxdegMin)+j+1);
 }
 for(let C=lo;C<=hi;C++)out.push([j,b,z,s,e,C,8*m-2*e-2*C-s]);
}}return out;}

function goodSitePairs(m, j, g){
 let best=Infinity;
 function step(seq, r, last){
  if(seq.length===m){if(!r){let v=0;for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)if(seq[a]+seq[b]>=j+3)v++;best=Math.min(best,v);}return;}
  for(let x=last;x<=j+1&&x<=r&&x*(m-seq.length)<=r;x++)step([...seq,x],r-x,x);
 }
 step([],g,0);return best;
}
function tight(k){
 const before=configs(k);
 return before.filter(([j,b,z,s,e,C])=>{
  const q=k-j-b,m=9-j,numFull=Math.max(0,z-j*(j-1));
  const numRich=Math.max(0,Math.ceil((C-e)/j));
  if(numFull*numRich>q)return false;
  const g=Math.max(0,s+z-j*j);
  if(numFull*Math.max(0,Math.ceil((g-m)/j))>q)return false;
  return goodSitePairs(m,j,g)<=q;
 });
}
const output=[20,21,22].map(k=>[k,configs(k).length,tight(k).length]);
if(JSON.stringify(output)!=="[[20,29,0],[21,125,0],[22,391,9]]")throw Error("swap profile");
```

## Nine final profiles: twenty-two arbitrary free edges suffice

The strongest conclusion here is **22** arbitrary free edges. The preceding replay leaves the following nine profiles (append the last line to its test to verify the exact list):
```js
if(JSON.stringify(tight(22))!=="[[1,19,1,10,4,3,40],[1,20,1,8,4,4,40],[1,20,1,9,4,3,41],[1,21,0,10,4,3,40],[3,19,6,13,3,4,21],[4,18,11,7,3,9,9],[4,18,12,5,3,9,11],[4,18,12,6,3,8,12],[4,18,12,6,3,9,10]]") throw Error("22-edge profiles");
```
Keep g for the actual count of good simple outsiders, so g≥max(0,s+z−j²).

**One isolate.** In all four profiles T is a matching of four edges. For each edge with c clean visitors and good-simple counts g_a,g_b, the endpoint cap gives c+g_a≤2 and c+g_b≤2. It supplies at least 2c+g_a+g_b−3 *disjoint* pairs of visitors, each pair adjacent to one common endpoint and independent:
- c=0: pair goods at the same endpoint; the count is at least g_a+g_b−2.
- c=1: with any good visitor use it and the clean one; there are at most two good visitors, so this gives at least g_a+g_b−1 pairs.
- c=2: use the two clean visitors; no good visitors then remain.
Negative lower bounds mean no requirement. Across all four link edges the chosen pairs are disjoint because every good visitor belongs to just one matching edge and every clean visitor has its one edge.

For the three profiles with z=1 the bound 2C+g−12 is at least 4,4,3 respectively (in the table order), more than the unaccounted budgets 2,1,1. For any candidate pair, remove the isolate and that pair's common endpoint and add the pair plus the zero outsider. There is no triangle through the zero outsider because it sees no retained T-site and the pair is independent. At most q pairs can be spoiled by edges free to the zero outsider. Thus one swap works.

The last profile has z=0, s=10, q=0 and g≥9. If g≥10, at least two sites have two good visitors each; the two-good-group swap already works. If g=9, choose a site with two good visitors and the single other simple visitor y, whose lone T-edge is nonfree. Remove the isolate and the good pair's parent, and add the two goods plus y. The goods are independent and have no retained T-neighbor; y sees at most one retained site, with a nonfree edge. No triangle uses y and a good, and any edge from y to a good is nonfree because q=0. This is safe.

**Three isolates.** Here q=0, z=6, C=4, e=3, m=6, and g≥10. The active link is a matching of three edges. Since z>q, the independent-pool caps c+g_a≤3 and c+g_b≤3 yield 2C+g≤18. The lower bound is already 18, so each endpoint attains its cap: every edge supplies an independent pool of three clean or good visitors using one endpoint. One zero group has at least two vertices because there are six zero outsiders assigned across three isolates. Remove the three isolates and one pool endpoint, then add its three visitors and two zero outsiders from that group. Both groups are independent and any cross-edge is nonfree because q=0. The zero group has no retained neighbors, so it creates no triangle, and the common omitted endpoint extends every possible clique through the pool. This gives ten safe vertices.

**Four isolates.** In each remaining profile q=0, z≥11, C≥8 and e=3. A zero group has size at least three by pigeonhole over four isolates, and an edge has at least three clean visitors. Remove the four isolates and one endpoint of that edge; add the three zeros and three clean visitors. The two chosen groups are independent, and all edges between them are nonfree because q=0. As before, a clique through a zero cannot include T, and a clique through clean visitors but no zero extends using the omitted endpoint. Hence this is safe.

All nine profiles are impossible. The unmarked-center result remains 27 from the cited proof. Nothing here proves extension of an entire maximum-degree neighborhood at 22 free edges, or the unrestricted conjecture.
