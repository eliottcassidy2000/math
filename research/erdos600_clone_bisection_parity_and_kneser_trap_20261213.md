# Erdős #600: a bisection clone has a parity cost, and the Kneser zero-syndrome bisection is a strict trap

This takes the full duplicate-or-retire subfamily of the [shared triangle fibre ledger](https://github.com/eliottcassidy2000/math/blob/7ac3115b6c85b0f09737ebe43566a362321d5c81/research/ramanujan_erdos600_thin_triangle_fibre_product_20261213.md). The [linked clone budget](https://github.com/eliottcassidy2000/math/commit/279000a03b4935c1a51ea08bf3cfe0a8bbb28604) is more general in keeping singletons; the [Kneser local edit obstruction](https://github.com/eliottcassidy2000/math/commit/649426a111b09a040e6d2050fe5e5317c268f6d4) concerns a different move on the original graph. Here the configuration being perturbed is a bisection of fibre assignments, not the edges of a graph.

## Exact transform

In a simple cap-one graph every old edge has precisely one triangle. Let A be the adjacency matrix, d the degree vector, and T the old triangles. Give vertex v either two copies (sign x_v=+1) or zero (x_v=-1). With equally many of each, the output order is unchanged. Only all-positive old triangles can support projected edges, and each such chart realizes all twelve edges of K_(2,2,2); every one of these edges has exactly two pages. Thus this is the exact projected optimum, even allowing incomplete contacts. Let S count triangles with an odd number of minus signs, i.e. the Hamming weight of the binary triangle–vertex incidence matrix applied to the deleted-set indicator over F_2. The exact gain is

    gain = (3/4) d^T x + (3/4) x^T A x - 3 S.

Indeed the indicator for all-plus on uvw is (1+x_u)(1+x_v)(1+x_w)/8. The sum of linear terms is d^T x/2 and the sum of pair terms is x^T A x/2 by unique pages. The product terms sum to |T|-2S. This is a parity check, not an analogy based on a shared integer.

On a d-regular host the first term vanishes. Writing t_i for the number of triangles with i minuses, use x_u x_v = (x_u x_v x_w)x_w to see that x^T A x/2 is 2(3t_3-t_1); equivalently the exact gain is **6(t_3-t_1)**. In particular every balanced zero-syndrome word gives equality, not a gain. A quadratic objective by itself cannot distinguish the two retained shores of a fixed cut. For a graph with second (algebraically largest on the orthogonal complement of constants) adjacency eigenvalue lambda, the gain is at most 3 n lambda/4 minus 3S. All multiplicities in {0,1,2}, including singletons, satisfy the weaker bound gain <= n max(lambda,0)/2 in a regular host: dropping the page requirement gives at most sum_(uv) w_u w_v edges, and x=w-1 has zero sum and squared norm at most n. No conclusion follows for thick fibres or for unconstrained repairs.

## A strict nine-exchange trap at KG(9,3)

Fix two marked points. Let Z be the triples containing exactly one of them and H the remaining triples. There are 42 triples on each side. Every old triangle is a partition of the nine points, so it meets Z in zero or two triples. The exact bisection therefore gives 840 edges, the original count. Exchanging mutually equal numbers s of H and Z labels, for each 1<=s<=9, strictly *decreases* the projected edge count.

To see this, let u removed H labels have no marks and v have both, s=u+v. Every original H-only triangle has one both-mark label and two no-mark labels. A no-mark label belongs to four such triangles (choose the third point of the both-mark triple); a both-mark label belongs to ten (partition its six-point complement into two triples). The lost H-only triangles number at least 4u+10v minus the old H edges among the removed labels, by the two-term union bound. There are at most uv cross edges and no edges among both-mark labels. Among no-mark labels the graph is KG(7,3), which is triangle-free and C4-free: two distinct triples have at most one disjoint common triple. Thus the no-mark edges are at most

    B(u) = min(floor(u^2/4), floor(u*(1+sqrt(4u-3))/4))  for u>=2,

and zero for u=0,1. The second ceiling follows by counting pairs of neighbors, summing binom(degree,2) <= binom(u,2), and applying Cauchy–Schwarz. Any new all-retained triangle must contain two admitted Z labels, one of each mark. The pair determines the old witness, so there are at most floor(s^2/4) new triangles. For s=1 through 9 the minimum of 4u+10v-uv-B(u)-floor(s^2/4) over u+v=s is respectively 4,6,8,8,8,7,6,4,1, all positive.

A concrete failure of the pairwise-only dictionary: exchange a single both-mark triple for any Z triple, then compare this bisection with its complement. The two signs have identical x^T A x. The first shore retains 60 full charts (ten lost, none gained); the opposite shore retains none because the added both-mark triple meets every original Z label. Hence the two exact projected edge counts are 720 and 0 with the same quadratic form.

The general [Erdős #600](https://www.erdosproblems.com/600) question is not resolved. The trap is for balanced 0/2 projections only. The next test is to find a provable positive separation t_3-t_1 on arbitrary high-edge regular cap-one hosts, or an actual extremal obstruction; singleton and thick-fibre assignments remain alternatives.

## Exact small replay

```js
const X=Array.from({length:512},(_,i)=>i).filter(i=>i.toString(2).replaceAll("0","").length===3);
const Z=X.filter(i=>[1,2].includes(i&3));
const H=X.filter(i=>![1,2].includes(i&3));
const T=X.flatMap((a,i)=>X.slice(i+1).filter(b=>!(a&b))
  .map(b=>[a,b,511^a^b]).filter(([,b,c])=>b<c));
const count=R=>{const S=new Set(R);return T.filter(t=>t.every(i=>S.has(i))).length;};
const h=H.find(i=>(i&3)===3);
const H1=H.filter(i=>i!==h).concat(Z[0]);
const Z1=Z.slice(1).concat(h);
if (X.length!==84||Z.length!==42||T.length!==280||
    count(H)!==70||count(H1)!==60||count(Z1)!==0) throw Error("chart counts");
for(const [i,b] of [4,6,8,8,8,7,6,4,1].entries()){
  const s=i+1;
  const B=u=>u<2?0:Math.min(Math.floor(u*u/4),Math.floor(u*(1+Math.sqrt(4*u-3))/4));
  const actual=Math.min(...Array.from({length:s+1},(_,u)=>
     4*u+10*(s-u)-u*(s-u)-B(u)-Math.floor(s*s/4)));
  if(actual!==b)throw Error("exchange bound");
}
```
