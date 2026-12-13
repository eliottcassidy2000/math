# Sharp unrestricted scalar probe rates at every fixed edit count

On balanced named rows colored by (Z/mZ)^d with a known scalar baseline, detect every nonempty edit set of at most t rows. Fix m≥2, d≥2 and t≥1. The optimal leading number of edge probes is
```
  [(d+1)/2 − 1/(2B_t)] per row,
  B_(2R+1) = 1+d+...+d^R,
  B_(2R)   = 1+d+...+d^(R−1)+d^R/(d+1).
```
The upper bound has O_(m,d,t)(1) rounding cost on arbitrary sufficiently large balanced boards, and the lower bound permits **unrestricted probe-star degrees**. It also applies to deterministic adaptive detection, by its unchanged transcript. This closes the higher-degree loophole in the [all-radius circuit-class theorem](https://github.com/eliottcassidy2000/math/blob/0694abd28f0bdb37ee8728adb84a26d7917d3da2/research/additive-seam-circuit-bank-all-edit-radii.md). The proof below is for odd t≥7 and even t≥8; the earlier exact leading results supply t≤6 (one via the degree bound, [two](https://github.com/eliottcassidy2000/math/commit/b8d970a9ce613b1d9e70fb5eb7ea89360473697a), [three](https://github.com/eliottcassidy2000/math/commit/8632eab5e25f87257f379616293ddcd7b37f38b3), [four](https://github.com/eliottcassidy2000/math/commit/4d7bb3ca37e5825e401243c6d110aef0b9460330), [five](https://github.com/eliottcassidy2000/math/commit/aeaa96cd5b1484c71458495570e7239f8a587036), [six](https://github.com/eliottcassidy2000/math/commit/849cbea9a96bbecb827c490cef4909274e0f817f)). The result is about scalar responses relative to the baseline, not absolute flags.

## Mod-p obstruction and tree packing

Reduce the observed directions modulo any prime p|m. An invisible field pattern lifts by multiplying its forms by m/p. At each vertex the observed star must have rank d, else a singleton is invisible. A vertex of degree d is a basis root, of degree d+1 an ordinary vertex, and of degree D≥d+2 a high vertex of excess e=D−d−1.

The dimension-count rule from the [seven-edit result](https://github.com/eliottcassidy2000/math/blob/2d1279ce8d70a5e9b443794cac149d342ab6a555/research/seven_edit_scalar_probe_rate_residue_rings_20261213.md) will be used in its simple form: if selected edges on at most t vertices outnumber the sum of the local codimensions (degree minus d), then a nonzero invisible response exists. Assign one variable per selected edge and opposite endpoint signs, zero on everything else. The local response equations impose at most the stated sum of relations. A nonzero edge variable gives a nonzero edited form. No relation coefficient is required to be a unit.

Remove all high vertices. For odd t=2R+1 use radius-R balls around basis roots; for even t=2R use radius-(R−1). These balls are disjoint rooted trees. Two roots at distance ≤t−1 give a path with more edges than relations. Two routes in a root ball yielding a repeated vertex or an extra internal edge give a connected graph containing the root and a cycle on at most t vertices, again with too many edges. Thus each root has d outward branches, and each nonroot interior vertex also has d, except branches lost to high vertices. In the even case all outgoing edges from the last layer to nonhigh vertices end outside the balls: an edge within a ball makes the cycle obstruction, and an edge between balls makes the short root-path obstruction. Each exterior ordinary vertex can absorb at most d+1 such outgoing edges.

Let T_j=1+d+…+d^j with T_(-1)=0. A contact from a high vertex to layer i costs
```
  w_i = T_(R−i−1)                                      odd, 0≤i≤R−1;
  w_i = T_(R−i−2) + d^(R−i−1)/(d+1)                    even, 0≤i≤R−1.
```
The even expression includes the lost exterior capacity from the last layer. These weights come directly from the layer recurrence A_(i+1)=d A_i−h_i, with h_i the number of high contacts from layer i. In the even case add the boundary requirement (d A_(R−1)−h_(R−1))/(d+1); in the odd case count only the ball vertices. In both cases B_t=d w_0+1 and w_i=d w_(i+1)+1 on consecutive layers. Writing l for the number of basis roots, the ordinary-plus-root count is at least B_t l minus the sum of the contact weights.

## Pay for missing branches with excess degree

At any high vertex, take e+2 contacts from that vertex to vertices in the root balls, and follow their tree paths to roots. If the sum of the e+2 route lengths plus one is at most t, this is impossible. Indeed the union after removing the high vertex is a forest with exactly one root per connected component, even if several routes meet. Its number of edges equals its sum of local codimensions. Adding the high vertex and e+2 distinct edges outstrips its e+1 relations. Using this prohibition, the weighted charge of a high vertex, **minus one for the vertex itself**, is at most B_t e.

- For d≥3 and e≥2, and for d=2 and e≥3, even giving all D contacts weight w_0 suffices: D w_0−1≤e(d w_0+1).
- For e=1 there are at most two root contacts. With two, there can be no additional weighted contact: lengths 1,1,≤R would fit. The charge is then at most 2w_0−1. With at most one root contact and d≥3, use w_0+(d+1)w_1−1≤B_t.
- For d=2,e=1, zero root contacts cost at most 4w_1−1≤B_t. With exactly one root contact there is at most one contact in layer one, since lengths 1,2,2 use just six vertices including the high vertex. The charge is then at most w_0+w_1+2w_2−1≤B_t.
- For d=2,e=2 there are at most three root contacts. With three there can be no further weighted contact, since lengths 1,1,1,≤R use at most R+4 vertices, within t in the stated ranges. The charge is at most 3w_0−1≤2B_t. With at most two root contacts, use 2w_0+3w_1−1≤2B_t.

Let E be the sum of the high excess degrees. Adding the high vertices into the packing now gives q≥B_t(l−E). Total degree is (d+1)q−l+E, proving the lower rate. This charging is why allowing high-degree stars cannot improve the circuit-class result.

## Attainment

Use the [all-radius labeled circuit packets](https://github.com/eliottcassidy2000/math/commit/0694abd28f0bdb37ee8728adb84a26d7917d3da2): d-ary basis-root trees, boundary matchings for odd t, or shared full-circuit boundary buffers for even t, followed by finite girth lifts. Their basis-root fraction is 1/B_t, with all other degrees d+1. Implement colored edges by shifts along the signed basis and its sum over Z/mZ. The circuit relation has all coefficients units (signs), so an invisible nonzero circuit response cannot end at a vertex with just one active edge. Any support on ≤t rows is a forest in the lifted graph; any nonempty active component must have two basis leaves, but basis roots are at distance at least t. This proves the upper bound over rings even when some nonzero scalars are zero divisors. Complete packets plus a bounded balanced dense remainder give the stated leading rate.

The geometric motif is to count local branches while charging missing branches, rather than assuming all stars are regular. These are probe budgets for a finite scalar detector, not a Moore-graph existence result.

## Integer charge replay

This verifies the weighted bound on 476,383 admissible degree/contact profiles over small dimensions and depths, after imposing only the short-route obstruction. The general inequalities are given above.

```js

function verify(d,R,odd){
 const t=2*R+Number(odd),den=odd?1:d+1,r=odd?R:R-1;
 let w=Array(r+(odd?0:1)).fill(0);
 w[w.length-1]=odd?1:1;
 for(let i=w.length-2;i>=0;i--)w[i]=d*w[i+1]+den;
 const B=d*w[0]+den;
 let n=0;
 for(const e of (d===2?[1,2,3,4]:[1,2,3,4])){
  const D=d+1+e,cnt=Array(w.length).fill(0);
  function go(i,left){
   if(i===cnt.length){
    // Any e+2 shortest weighted contacts induce a dependency if their
    // total root-route lengths plus the high vertex fit in t rows.
    let arms=e+2,tot=1;
    for(let j=0;j<cnt.length;j++){const k=Math.min(arms,cnt[j]);tot+=k*(j+1);arms-=k;}
    if(!arms&&tot<=t)return;
    const W=cnt.reduce((a,x,j)=>a+x*w[j],0)-den;
    if(W>B*e)throw Error([d,R,odd,e,cnt]);
    n++;return;
   }
   for(let a=0;a<=left;a++){cnt[i]=a;go(i+1,left-a);}
  }
  go(0,D);
 }
 return n;
}
let cases=0;for(let d=2;d<=7;d++)for(let R=3;R<=7;R++){
 cases+=verify(d,R,true);if(R>=4)cases+=verify(d,R,false);
}
console.log(cases);

```
