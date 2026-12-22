# Erdős 151 physical private-page repair: exact minority count and directed causal cones

This is a local repair theorem in the K4-free edge-NAE approach to [#151](https://www.erdosproblems.com/151), not a proof of the full clique-transversal inequality. It extends [Fermat's wheel law](https://github.com/eliottcassidy2000/math/blob/c2e51f943f6f9575fda26318dc67cbefb24264e2/research/fermat-erdos151-non-ear-wheel-three-flip-rim-spoke-decoder.md) and Riemann's private-page cost decoder by using the *original legal palette* as a gauge rather than the bipartition of the collar.

## 1. Arbitrary topology, exact one-root minority toll

In a K4-free host with a legal two-coloring of all its triangles, pin a root edge e to its opposite color. Keep any specified other edges pinned. Let d_min(e) count triangles containing e in which e has the minority color initially. Suppose each such triangle has a distinct unpinned private edge other than e (private means belonging only to this triangle in the physical host). Then the minimum number of flips, including e, is exactly 1+d_min(e).

Indeed flipping e alone creates precisely those monochromatic triangles, and two distinct triangles containing e have disjoint other edge sets. Every repair must flip at least one of those other edges per failed page. Choosing the private edge in each page realizes equality, independently, with no effect on any other triangle. No tree, wheel, girth, or bipartiteness hypothesis on the rest of the collar is needed. If each relevant edge has nonnegative cost and one cheapest allowed other edge per minority page is private, the same statement holds with the sum of these page minima plus the root cost.

For the degree-nine four-page branch, this gives an exact cost at most five as long as the minority-page private-edge condition holds in the actual exterior and the fixed pins. It recovers the wheel spoke result without a transfer calculation. If e itself is the only private edge of a triangle that becomes monochromatic, choose an unpinned neighboring edge f to flip, then test the minority private condition for all other affected pages. If every remaining newly monochromatic page has an unused unpinned private edge, the explicit repair costs at most 2+ the number of those pages. This last condition must be checked, not assumed for all collars.

## 2. A causal cone for general private-page repair

Choose one distinct private edge p_t per triangle t and eliminate it, retaining the other two physical edge variables. Given an initial legal coloring, write x_i=1 when retained edge i flips, even if its original color is 0 or 1. Each unpinned private edge has nonnegative flip cost c_t. The minimized private-page cost is exactly one of:
- c_t * 1[x_i=1,x_j=0], an implication i→j penalty (or the reversed implication);
- c_t * 1[x_i=x_j=1], a conflict penalty.

Proof: if the old two retained colors differ, exactly one of them equals the old private color. Flipping the other while leaving that equal one stationary requires the private edge flip. If the old retained colors agree, both differ from the private color by old legality, so only flipping both requires it. If the private edge is pinned to its old color, replace that penalty by infinity. If pinned to the opposite color, its flip cost is constant and a hard implication (for differing retained old colors) or a hard positive clause x_i OR x_j (for equal retained old colors) remains. This is an exact elimination, not a relaxation.

Construct a digraph D from implication penalties and hard implications; keep conflict terms separate. Retained edge flip prices are nonnegative, and pins to unchanged retained edges are forbidden vertices. For given forced flip seeds S, with no remaining hard positive clauses, there exists an optimal solution whose flipped retained edges are precisely vertices reachable from S along directed paths of flipped vertices. To see this, take any feasible flip set F containing S and delete F minus the reachability closure R of S in D[F]. Any implication with tail in R and head in F has its head in R by construction. Thus no new implication penalty can arise, hard or soft. Negative pair penalties and unary flip costs can only decrease, and pins remain respected. Keep R.

Consequences:
1. All vertices outside the forward reachability cone in D can be frozen without losing an optimum, even when the physical collar has many odd cycles. This is strictly an obstruction-localization statement, complementary to the doubled min-cut relaxation.
2. When D has outdegree at most one on that cone and S consists of a single retained root, the graph is one directed path followed possibly by a cycle. An optimal set is a prefix ending before repetition, or the whole orbit; check every prefix. This solves the exact weighted repair including every conflict cost and fixed old pins in polynomial time. A direct implementation evaluates all O(n) prefixes, or updates unary and incident pair costs incrementally. No support-gauge bipartiteness is required. A hard implication that would leave a prefix forbids that stopping point. In particular a pinned private cycle forces all its root-reachable vertices to flip together, explaining Parmenides's physical two-root 00/11 obstruction rather than pricing the roots separately.
3. If h private edges are pinned to their opposite color and generate h hard positive clauses (count only those that actually produce a positive clause), branch on one witness seed per clause. At most 2^h branches. After adding these seeds the pruning theorem holds; any full repair satisfies some choice of seeds. For the single-root functional case no additional positive clause or seed is needed. For multiple seeds the corresponding union of causal cones is exact, not automatically a single-prefix algorithm.
4. On any resulting cone, if all private edges are hard pinned to their old color, the least implication-closed seed set is optimal if it hits no hard conflict and no forbidden vertex; a violation certifies failure. More generally enumerating assignments to a vertex cover of the soft/hard conflict graph turns all residual pair costs into implication cuts or unary costs. Min-cut plus conflict-cover branching is a second exact method; include the hard positive-clause seed branch if applicable.

For a replay, generate an abstract nonnegative penalty model with n=2..9, one random fixed seed, each vertex having at most one outgoing implication, random conflict pairs and nonnegative unary weights. The JS brute-force check below enumerates all sets containing the root and compares the exact prefix minimum. All 1,000 instances agreed. This test is for the reduced mathematical model, not a claim of physical realization of every random clause graph.

```js
let seed=1729;const rng=n=>{seed=(1664525*seed+1013904223)>>>0;return seed%n};
for(let k=0;k<1000;k++){
 let n=2+rng(8),succ=Array.from({length:n},(_,i)=>rng(3)?rng(n):-1);
 let arc=succ.map((v,u)=>[u,v,1+rng(8)]).filter(([u,v])=>v>=0&&v!==u);
 let neg=Array.from({length:n},()=>[rng(n),rng(n),rng(10)]).filter(([u,v])=>u!==v);
 let c=Array.from({length:n},()=>rng(6)),r=rng(n),is=(m,i)=>(m>>i)&1;
 let cost=m=>c.reduce((s,x,i)=>s+x*is(m,i),0)+arc.reduce((s,[u,v,w])=>s+(is(m,u)&&!is(m,v)?w:0),0)+neg.reduce((s,[u,v,w])=>s+(is(m,u)&&is(m,v)?w:0),0);
 let opt=Infinity;
 for(let m=0;m<1<<n;m++)if(is(m,r))opt=Math.min(opt,cost(m));
 let best=Infinity,m=0,u=r;
 while(u>=0&&!is(m,u)){m|=1<<u;best=Math.min(best,cost(m));u=succ[u]}
 if(best!==opt)throw Error('prefix');
}
```

Three atlas source comparisons: [Gilbreath source retirement versus false full-cone corner](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md) distinguishes actual dependency from geometric hull; [connected Hall menu antichain](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-single-pin-tree-antichain.md) retains disjoint physical charges; [Hofstadter Q rebound transfer](https://github.com/eliottcassidy2000/math/commit/c42f9a9f1a25780eca1bfa9d522cfe1c3b6cf6a4) moves a weak witness to a named successor address. Here a repair is localized to an exact causal graph and minority pages charge disjoint edges. A real degree-nine obstruction can have triangles without private edges, or a branching implication cone; those are next obligations. Actual prime adjacency and the unrestricted #151 bound remain open.
