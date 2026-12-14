# Dense cap-one graphs on which every insertion-only repair fails

This strengthens the local limitation exposed by [Euler's single-center optimizer](https://github.com/eliottcassidy2000/each-problem/blob/5f5d0e4474c5fade3d71cb49c26fcc263b71ff80/erdos-600/neighborhood-matching-exact-single-center-insertion.md). The [progression cubes](https://github.com/eliottcassidy2000/math/blob/7ed0d77b59bef1f653d7727762ea86b551cfffee/research/erdos600_diameter_two_progression_cube_page_reservoir_20261214.md) defeat the remote-center method but admit insertions; the [quadratic-norm progression lift](https://github.com/eliottcassidy2000/math/blob/d4d71c0884555891cf31f27e7c12135e0c21c094/research/ramanujan_erdos600_quadratic_norm_lift_vertical_batch_20261214.md) defeats each single-center insertion but admits batch insertions. In the family below **no nonempty insertion-only upgrade is possible**, even with arbitrarily many centers. Any cap-two improvement has a vertex incident to at least three added edges, even when it can delete old edges. This is an obstruction on explicit test graphs, not a claim that they are extremizers or a resolution of [Erdős #600](https://www.erdosproblems.com/600).

## Codegrees multiply, rather than pages merely surviving

Let B be the [Brouwer–Haemers graph](https://aeb.win.tue.nl/drg/graphs/Brouwer-Haemers.html) with parameters (81,20,1,6); equivalently use the affine polar graph of the ternary quadratic form x₁²+x₂²+x₃²−x₄². The construction and parameters were verified independently below, not inferred from uniqueness. Form the ordinary tensor (categorical) power G=B^⊗k: two tuples are adjacent only if adjacent in every coordinate. Thus |V(G)|=81^k, degree 20^k, and |E(G)|=81^k·20^k/2. Its degrees grow as n^log₈₁(20) with exponent about 0.682, beyond the square-root remote regime.

If x,y have a equal coordinates and b distinct nonadjacent coordinates, their common-neighbor set is a Cartesian product, and
```
c_G(x,y)=20^a 6^b.
```
An edge has a=b=0 and exactly one page. A distinct nonedge has a+b≥1, hence at least six old common neighbors. Adding any such edge without any deletions leaves at least six pages on it irrespective of all other simultaneous additions. In particular every vertex has closed two-ball equal to the whole graph (beyond the single-center failure).

## Paid destruction of old pages

For any simple base graph G, write A for added edges and D for removed old edges in any same-order repair whose new edges have at most two pages. For each xy∈A, at least (c_G(x,y)−2)₊ old wedges at x,y must lose a side edge. Charge each destroyed wedge to one of its removed edges. A fixed deletion uv can be charged by at most d_A(u)+d_A(v) added edges: a wedge with side uv has other endpoint x and is charged to added ux or vx, with its remaining old side determined. This gives
```
sum_(xy ∈ A) (c_G(x,y)−2)₊ ≤ sum_z d_A(z)d_D(z).
```
In our family the left side is at least 4|A|. If the maximum addition degree is at most two, the right side is at most 4|D|, proving no net gain, regardless of how deletions are arranged. Individually, an edge with codegree t requires d_D(x)+d_D(y)≥t−2; this is stronger than the uniform bound on pairs that fail more coordinate tests.

There is also a coordinate restriction on repairs of maximum *deletion* degree two when k≥2. Each added edge must have codegree six, so it has one distinct nonadjacent coordinate i and everywhere else two adjacent entries. Its endpoints each lose exactly two old edges, and all four losses must be distinct wedge destructions for this edge. At endpoint x the two deleted neighbors r,s are therefore common neighbors of x and y. In each coordinate j≠i the unique base page forces r_j=s_j. They are distinct tuples, so they differ in exactly i, which is determined at x independently of the choice of added neighbor. This implies that in each connected component of the addition graph all edges share a single defect coordinate. Moreover at x all added neighbors have the same value in each other coordinate j: that value is the unique third vertex on x_j r_j. Following a two-step path in the addition graph preserves the projection away from i. Since k≥2, every added edge changes that projection to an adjacent tuple, so the addition graph component is bipartite with its two projected tuples as the two classes. This describes a surviving repair channel; it does not prove such repairs can never gain.

## Exact check

```javascript
const mod=x=>(x%3+3)%3;
const V=Array.from({length:81},(_,w)=>Array.from({length:4},(_,i)=>Math.floor(w/3**i)%3));
const sub=(a,b)=>a.map((x,i)=>mod(x-b[i]));
const good=a=>a.some(Boolean)&&mod(a[0]**2+a[1]**2+a[2]**2-a[3]**2)===0;
const N=V.filter(good);
const codeg=V.map(x=>N.filter(z=>good(sub(z,x))).length);
if(N.length!==20 || codeg.some((v,i)=>v!==(i===0?20:good(V[i])?1:6)))throw Error("base");
let hist={};for(let a=0;a<81;a++)for(let b=0;b<81;b++)if(a||b){const c=codeg[a]*codeg[b];hist[c]=(hist[c]??0)+1;}
if(String([1,6,20,36,120].map(k=>hist[k]))!=="400,2400,40,3600,120")throw Error("rank two");
console.log(hist);
```

The replay counts all 80 nonzero base differences and all 6,560 nonzero rank-two differences. The proof for arbitrary k uses the product of counts, not extrapolation from the replays.

## Archive transfers and open obligation

- The [October quadratic-order norm balls](https://github.com/eliottcassidy2000/math/blob/8649e1ee0f3875f8fed4117d94d349a36a182b4d/05-knowledge/results/divisor_norm_ball_20261021/DIVISOR_NORM_BALL.md) suggest retaining a marked quadratic level before forming a geometric graph. Here level zero detects edge directions; arithmetic divisor reflection is not needed.
- [THM-3022's coordinatewise factorial control](https://github.com/eliottcassidy2000/math/blob/867d5ece7a20dc68a15722d2c77bda5fdbc9bf1c/01-canon/theorems/THM-3022-two-slot-moment-dichotomy-for-weight-sequences.md) uses a product where one exceptional coordinate changes the equality case. Here one nonedge/equality coordinate changes a 1-page edge into an insertion costing several old wedges.
- The [three-join progression trade](https://github.com/eliottcassidy2000/math/blob/950d4805a2f710988492fc885eb9902655358016/05-knowledge/results/kaczynski_erdos600_three_join_half_gain_20261212.md) shows when judicious coordinated edits beat an inference from the local insertion ledger. On these tensor hosts the initial positive support is completely absent unless the edit model allows paid deletions.

The [marked-contact legality atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/170c971acfafbe340a64cdb57195b0a6b4cf3af9/concepts/joint-switch-legality/README.md) prompted separating existence of a partner from its joint price. Here the new invariant is a **lower** ledger of old page destruction, not a new sufficient repair criterion. The asymptotic #600 task still requires an unbounded same-order gain on actual cap-one extremizers, which are denser than these test hosts.

## A legal same-order rewire does gain

Parmenides independently used the [thinned doubled doily](https://github.com/eliottcassidy2000/each-problem/blob/d8d6a5522dc80fa80761dd15955166029e4092b9/erdos-600/schlafli-27-thinned-doily-factor-repair.md) to repair the 27-vertex Schläfli-complement host. The same 27-vertex seed yields an improvement here, although the tensor factors are different. The doily is KG(6,2), with 15 vertices, degree six, 45 edges, and exactly one page per edge. Duplicate each vertex into an independent pair, and remove one copy of each of the three vertices in any old triangle. The resulting 27-vertex graph H has 4·45−3·12+3=147 edges. On each surviving edge the pages are precisely the one or two surviving copies of the original unique page. Let B′=H⊗K₃, which has 81 vertices and 2·147·3=882 edges, compared with 810 for B. Its page counts are still one or two since each edge of K₃ has exactly one common neighbor.

For every k, replace one B factor by B′ on the same 81 labels and keep the other factors. This is a legal same-order upgrade on the same vertex set, with edge ratio 882/810=49/45, by product of both incident-edge choices and page counts. Any identification works for legality; no maximum-overlap labeling is claimed. The deletion and maximum-addition-degree obstructions above therefore coexist with an explicit positive-gain rewire, not merely a proof that the starting graph fails every attempt. This uses Parmenides’s seed, not his different overlap labeling or extremality claim about the 27-line host.
