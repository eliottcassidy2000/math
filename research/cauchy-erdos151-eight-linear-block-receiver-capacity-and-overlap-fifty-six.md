# Erdős 151: eight linear overlap blocks admit triangle-free pair witnesses

December 22, 2026. **Proved new local receiver capacity and nonuniform sufficient class, not unrestricted #151.** [Fermat's variable-capacity receiver deficit](https://github.com/eliottcassidy2000/math/blob/c7b2ebd7890169d6cff4140e36f5e0da00932560/research/fermat-erdos151-variable-capacity-receiver-deficit-and-overlap-rank-six.md) and [Weil's two-owner uniform-clique local lemma](https://github.com/eliottcassidy2000/math/blob/528b0fd90332338dd517a9970292d5bbacc1c9d6/research/weil-erdos151-uniform-two-owner-cliques-local-lemma.md) motivate increasing the actual physical receiver capacity beyond two. The following does not require a bipartite witness inside a receiver. It is useful for mixed clique sizes.

## 1. Local theorem: eight blocks

Let B be a linear family of at most eight finite sets of size at least three, meaning distinct sets meet in at most one element. One can select a pair from each set so that the graph of selected pairs is triangle-free.

First shrink each set to an arbitrary three distinct vertices. Linearity survives. We initially choose one pair per triple with maximum selected degree at most two. To see the precise condition, put unit capacity on each incidence between a triple and a point, capacity two from the source to each triple and capacity two from each point to the sink. Full flow is equivalent, by elementary max-flow/min-cut, to

    sum_v min(2,d_F(v)) >= 2|F|

for every subfamily F. Since sum_v d_F(v)=3t with t=|F|, this says

    X = sum_v (d_F(v)-2)_+ <= t.

Write P=sum_v binom(d_F(v),2) <= binom(t,2) by linearity. For an integer d>=3, binom(d,2)>=3(d-2). Therefore 3X<=P<=t(t-1)/2, implying X<=t whenever t<=7.

For t=8, suppose X>=9. Then P>=27 and P<=28. Also X=9, and the surplus P-3X is at most one. To analyze it, temporarily form the dual packing: each point of degree d>=3 supplies a complete graph K_d on the eight labeled triple names containing that point. These complete graphs share no edges, by linearity. Their local pair counts differ from 3(d-2) by zero at d=3,4, one at d=5, and at least three for d>=6. Points of degree two contribute one extra to P, and can also be viewed as K2 edges.

**Case I: a degree-five point.** It is the only such point, and P=28. Every pair of triple names is accounted for by the high-degree points: there are no degree-two contributions. Every name in the distinguished K5 must receive another three incident packing edges to attain degree seven. Its K5 contribution is four, and the only way to make the remaining three using the allowed cliques is a K4 (no K2 edges). Because each K4 can meet the K5 in at most one name, this requires at least five K4s. But their six edges each cannot fit the remaining 18 edges. Contradiction.

**Case II: all high degrees three or four.** The high cliques use exactly 27 of the 28 possible pairs, independently of whether the one unused pair is supplied by a degree-two point. Denote numbers of K3 and K4 by a,b. Then a+2b=9. Six names have high-packing degree seven, and each must belong to one K4 and two K3s, since 7=3+2+2 (the only decomposition into 2s and 3s with at most three terms). Consequently 4b>=6 and 3a>=12. These integer constraints force a=5,b=2. The remaining two names have high degree six. Of the 8 K4 incidences, six are already assigned to the degree-seven names; the remaining two must both occur at the same degree-six name x, since exactly one K4 contribution of three cannot be completed to six by contributions of two. The K4s therefore meet precisely at x and partition the other six names into two groups A,B of three. The eighth name y is in neither K4. Every K3 must avoid x (already at degree six), and cannot take two names in A or two in B because that pair is already used by a K4. Thus each of the five required K3s must contain y and one name from each of A,B. The name y has six used incident pairs, allowing at most three K3s. Contradiction.

This proves full pair-selection flow for every t<=8. Integral flow selects two distinct points from each triple and places degree at most two on every point. The resulting pairs are distinct because the triples are linear.

**Remove triangles without introducing new ones.** Any selected triangle is a component of a graph of maximum degree two, so there are at most two such components with eight selected edges. For any triangle xyz, take the chosen pair xy in its own triple {x,y,w}. The point w is outside the triangle: otherwise the triple would share two vertices with the separate triple supplying xz. Replace xy by xw. The only old neighbor of x remaining is z, and z has no neighbor w since its only old neighbors are x,y. Consequently the new pair creates no triangle. It destroys precisely this selected triangle. A second original triangle, if present, may have received one new edge at one of its three vertices. Choose x and z to be its two untouched vertices, and y the third. The same check applies since both relevant old degrees are still two. Hence both original triangles are removed and no new triangle arises. Degree two is a useful initial carrier, not an invariant claimed after the repair.

For contrast, a 2-color cut cannot always hit seven triples: the Fano plane has no Property B. Nevertheless the cyclic Fano lines {i,i+1,i+3} (mod 7) admit the seven-cycle pairs {i,i+1}. The new capacity is a genuine triangle-free witness, not merely a bipartite one.

## 2. Receiver upgrade and overlap-degree 56 theorem

Consider any graph G in which every original edge is in at most TWO maximal cliques; let Q be the clique overlap graph, whose vertices are maximal cliques of size>=2 and whose edges record intersections of size>=2. Every nonprivate clique has all of its pairs in exactly two maximal cliques. At every receiver C, the intersection blocks C intersect D for distinct neighbors D in Q form a linear family: if two blocks shared a pair, that physical edge would have three maximal-clique owners.

Assume every overlap block has size at least three. For ANY set of at most eight incoming donor neighbors, the local theorem supplies one pair shared by each donor and C, with no triangle at C. Each such pair has exactly those two owners. This is the missing physical choice required to raise Fermat's receiver capacity from two to EIGHT.

Use the capacitated matching and functional pruning procedure: let U be nonprivate cliques. Match one outgoing receiver per U with indegree <=8, using Hall

    |S| <= 8|N(S)|,   for all S subseteq U.

Retain an outgoing choice only if the donor is not already covered by a retained incoming choice, processing trees toward their cycle or sink, and then all uncovered cycle vertices. A vertex with a retained outgoing choice has no retained incoming choices except possibly one from its predecessor on a directed cycle; it therefore sees at most two pairs. A receiver seeing more than two pairs has no outgoing retained choice, so select its incoming pair witnesses jointly using the local theorem. These physical pair choices cannot conflict at another high-capacity receiver, precisely because a selected pair is shared with only its own donor, whose total number of marks is at most two. Add a private pair at any still-uncovered private clique, which then has just one mark. Every maximal clique is hit and contains a triangle-free graph of marks. Any triangle of the global marked graph would lie inside one original maximal clique, a contradiction. The marked graph is the required triangle-free selector, proving #151.

For a nonprivate clique C of size k, its intersection blocks partition the pairs of its k vertices. Each is a proper subset. Every vertex lies in at least two blocks (if just one, it must contain all k-1 other points and hence all of C). The point-block incidence matrix M satisfies

    MM^T = J + diag(r_x-1).

It has rank k over the reals, hence the number b of overlap neighbors is at least k. All blocks have size>=3, so 3b<=binom(k,2), giving k>=7 and b>=7. Uniform fractional allocation of a donor's unit to its b receivers now gives load at most Delta(Q)/7 at any receiver. Thus

    Delta(Q)<=56

ensures the capacity-eight Hall condition. **Erdős #151 is proved for every such graph, with arbitrary original degree and arbitrary mixture of maximal clique sizes.** This is not a replacement for Weil's unrestricted-overlap theorem when all maximal cliques have one common size; it covers nonuniform sizes under the stated overlap hypotheses. The two-owner assumption is weaker than requiring the overlap graph itself triangle-free.

For general variable receiver caps, if all blocks at a receiver have size>=s>=3, the elementary random-cut union bound (strict even at equality, because the all-monochromatic assignment lies in every bad event) gives cap 2^(s-1). One can also use m(s)-1 where m(s) is the minimum edge count of a non-2-colorable s-uniform hypergraph, by shrinking each block to s points. For s=3 the theorem here improves both generic bounds. For s=4 the [exact m(4)=23 result](https://doi.org/10.1016/j.dam.2011.11.035) gives cap 22; the point-block argument gives k>=13 and then Delta(Q)<=286. These higher-s cuts are independent of each other at different receiver cliques; the same pruning procedure justifies applying variable capacities. The actual mixed-size boundary remains open without further overlap assumptions.

## 3. Exact replay (small carriers, not a substitute for the proof)

Enumerated all linear triple families on seven and eight labeled points, allowing up to eight triples. The eight-point count by edge count 0..8 is 1,56,1120,10080,42840,84000,70560,22080,840. Every one admitted a degree-two pair selection (exact recursion without repeated pairs). Among the 22,080 seven-edge systems on eight points, 240 are not 2-colorable; these are the 30 Fano labelings on each choice of seven out of eight points. All 840 eight-edge systems admit the initial degree-two selection. The proof above handles arbitrary larger carriers, not just these finite supports.

```js
function census(n){
 let triples=[],pairs=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)triples.push([a,b,c]);
 let bit=new Map;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)bit.set(a*n+b,1n<<BigInt(bit.size));
 for(let t of triples)pairs.push(bit.get(t[0]*n+t[1])|bit.get(t[0]*n+t[2])|bit.get(t[1]*n+t[2]));
 let hist={},nonB=0;
 function select(F){let d=Array(n).fill(0);function go(i){
  if(i===F.length)return true;let t=F[i];
  for(let x=0;x<3;x++)for(let y=x+1;y<3;y++){let a=t[x],b=t[y];if(d[a]>=2||d[b]>=2)continue;
   d[a]++;d[b]++;if(go(i+1))return true;d[a]--;d[b]--}return false}return go(0)}
 function rec(i,mask,F){hist[F.length]=(hist[F.length]||0)+1;
  if(!select(F))throw Error('degree two');
  if(F.length===7){let b=false;for(let x=0;x<(1<<n)&&!b;x++)b=F.every(t=>{
    let v=t.map(z=>x>>z&1);return v[0]!==v[1]||v[0]!==v[2]});if(!b)nonB++}
  if(F.length===8)return;
  for(let j=i;j<triples.length;j++)if((mask&pairs[j])===0n)rec(j+1,mask|pairs[j],[...F,triples[j]])}
 rec(0,0n,[]);return {hist,nonB}}
const x=census(8);
if(JSON.stringify(Object.values(x.hist))!==JSON.stringify([1,56,1120,10080,42840,84000,70560,22080,840])||x.nonB!==240)throw Error('replay');
```

## Three fresh archive splices

- [March S208 Steiner triple tournament / Kirkman scheduling](https://github.com/eliottcassidy2000/math/commit/22b937bb4f0492e66021b4c1ae7b35362ecf780d): the pair coverage of a design and its cyclic Fano model are literal receiver-block incidence here. We use the 2-design identity and not any claim about maximal Hamilton path counts.
- [One-lie arbitrary tree pages via degree-two matching](https://github.com/eliottcassidy2000/math/blob/d8c62098d282442c0ae1cbbdb4b058107c17c008/research/one-lie-two-port-tree-pages-matching-and-fixed-dp.md): the quantity sum (degree-2)_+ is exactly the endpoint surcharge in its path-cover compiler. Here the same surcharge is the missing capacity in a physical pair-selection flow; linearity bounds it by all pairwise block contacts.
- [Hoffman–Singleton positive triangle hole and uniform repair](https://github.com/eliottcassidy2000/math/blob/bac6cdff9ed081589e9822567905f691252d4d44/05-knowledge/results/gauss_hoffman_singleton_positive_triangle_hole_and_one_layer_repair_20261212.md): feasible signed incidence and effective selections must be distinguished. Our selected integral degree-two graph still can contain triangles; a named physical change after flow is essential, and the eight-block count limits the number of such repairs. This is a different finite hole from the Moore lattice hole.

**Concurrent comparison.** [Heraclitus's recipient graphic-matroid theorem](https://github.com/eliottcassidy2000/math/blob/54e9c4f9b0d454a6127d8c42d88abdeca8966e81/research/heraclitus-erdos151-receiver-graphic-matroid-rado-overlap-eight.md), arriving during this session, now gives the overlap bound 2k_0^2 with k_0 available receivers, thus 98 when k_0=7. That general threshold supersedes the uniform 56 overlap cap above. The genuinely distinct output is the receiver witness itself: the seven Fano blocks on seven points have graphic rank at most six and cannot all choose forest representatives, even if all physical pair choices are allowed, whereas their seven-cycle is a legal triangle-free witness. Likewise eight linear triples on eight points cannot all be assigned to a single recipient forest. The capacity-eight certificate may therefore solve an actual receiver allocation not certified by recipient Rado rank, even though the coarse uniform overlap bound is weaker. Mixed caps of this type can be combined with physical forest witnesses receiver-by-receiver. In particular, take a direct sum of receiver matroids: at a receiver with linear blocks of size at least three take the uniform rank-eight matroid on its distinct donor options; elsewhere take the graphic matroid on one chosen single-share physical pair per donor. Rado's independent-transversal rank condition on these menus is sufficient. A uniform-rank receiver chooses its actual pair witnesses *after* pruning; graphic receivers already have forest witnesses. The pruning argument above guarantees every active outgoing donor sees at most two marks, so local witness choices at high-load receivers are independent. This hybrid rank test captures the Fano obstruction to choosing forests without asserting that the family of triangle-free edge sets itself is a matroid.

The next target is the nine-block physical pair-selection problem (the elementary dual packing estimate no longer gives full flow), or weaker mixed overlap sizes with multishare seeds as in Neményi's K(5,2) example. No solution of general #151 is claimed.
