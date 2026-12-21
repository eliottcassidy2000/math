# Saturated crowns at 4q+1: conference graphs or symmetric designs

[Riemann's cyclic obstruction](https://github.com/eliottcassidy2000/math/blob/75ec9231f8854c3f9ecfb578cf065c618c9d5b5b/research/riemann-gilbreath-crown-cyclic-prime-power-descent-obstruction.md) distinguishes C9 from C3×C3 as translation clocks, and [Littlewood's port-area law](https://github.com/eliottcassidy2000/math/blob/1a8086e97455da442f5f3ebd1ba52a013fc11782/research/littlewood-gilbreath-crown-port-area-and-projective-restriction.md) measures a saturated port. Combine them with the marked matrix seam: **every** exact-two nine-port cover of the nine-label crown is the 3×3 rook graph under its canonical neutral-label matching. This does not assume translation symmetry, a common rectangle shape, or symmetry of either initial matrix.

More generally, at n=4q+1 labels, a saturated exact-q cover (n ports) belongs to precisely the following two types:
1. One neutral label per port. Under the canonical matching, the left incidence is the adjacency of a strongly regular graph with parameters (4q+1,2q,q−1,q); the right shore is the set of its nonneighbors other than itself.
2. A full two-shore partition in every port, only possible if q=k(k+1)/2. Up to exchanging shores, the left incidence is a symmetric design with parameters (n,k²,k(k−1)/2); the right incidence is its transpose complement.

Conversely any such graph or such design produces a saturated exact-q cover. This is a classification by incidence structures, not an existence assertion for every q. In particular a balanced port cannot coexist with a full one at saturation.

## Proof
Set A (labels by ports) and B (ports by labels) binary, AB=q(J−I), where J is the all-ones matrix. Both matrices are invertible. As in Littlewood's [rank-saturation proof](https://github.com/eliottcassidy2000/math/blob/c23dc687e2e4ae1c4351adbce456d6948bd5de43/research/littlewood-gilbreath-exact-crown-rank-saturation-obstruction.md), BA+qI=u vᵀ with u primitive positive integral, v positive integral, and u_i v_i=q. The port's left size is proportional to 1/u_i, its right size proportional to u_i, and their product is q(n−1)=4q². They sum to at most n by disjointness. By AM–GM the integer sum is 4q or 4q+1. The first gives sizes 2q,2q and the second has discriminant 8q+1. In the latter case write 8q+1=(2k+1)²; sizes are k² and (k+1)².

To check uniformity, all possible left sizes in this exceptional case are k²,k(k+1),(k+1)². The reduced ratio of neighboring sizes is (k+1)/k. If both occur, the associated two u-values would force both k and k+1 to divide q; but coprime k and k+1 have product 2q. Using both extremes instead forces (k+1)² to divide q, also impossible. Therefore all ports have the same left size l and right size r. Row sums of B equal r, and columns of A sum to l. Applying AB to the all-ones vector gives A row sums l. The left all-ones vector gives B column sums r.

When l=r=2q, every label is missing once across the n ports: each label occurs 2q times on each shore, with no overlap. Each port misses one label too. Reindex ports by this permutation so B=J−Aᵀ−I. Then
```
AAᵀ + A = qJ + qI.
```
In particular A is symmetric with zero diagonal. The off-diagonal identity says adjacent vertices have q−1 common neighbors and nonadjacent vertices q. Conversely these exact counts give the displayed matrix identity and hence AB=q(J−I).

For full ports take l=k² by exchanging shores if necessary. Now B=J−Aᵀ, and
```
AAᵀ = (l−q)J + qI.
```
Together with uniform row and column sums l this is the symmetric design condition, and conversely it gives exactly the requested count tensor.

## Nine labels: uniqueness without a Frobenius hypothesis

At q=2 there is no full case. In the graph with parameters (9,4,1,2), the neighbors of each vertex induce a matching of two edges, so each vertex is on two triangles and each edge is on exactly one triangle. The six triangles form an intersection graph: distinct triangles meet in at most one vertex, and each triangle meets three others. The intersection graph is triangle-free, since three pairwise intersections would be three distinct vertices making another triangle, despite each edge lying on a unique triangle. A triangle-free cubic graph on six vertices is K3,3: the three neighbors of any vertex must each meet both of the remaining vertices. Thus the original labels are the edges of K3,3 and adjacency is sharing an endpoint. This is the rook graph, proving uniqueness up to relabeling, including lookup of the ports via their unique missing label.

The automorphism group on labels is the K3,3 automorphism group of order 72. Every element preserving the parts has order dividing 6, and the square of a part-exchanging element preserves the parts. In particular there is no 9-cycle action on the labels preserving an exact optimal cover. Independent shifts of the two triples provide the product clock. This recovers the order-nine obstruction as a graph-level classification, not merely a restriction on single cyclic orbits.

This is the formal fixed-sum Gilbreath carrier. The dictionary with [marked paired tilings](https://github.com/eliottcassidy2000/math/commit/14b21c56668a8634c0f75894d3ce9a3d0d0fda2a) is that the recovered neutral permutation supplies the missing seam address; integer tensor saturation forces a symmetric adjacency even though the binary factors were not initially symmetric. There is no consequence here for prime gaps or the infinite leading wall.

## Replay
```js
const ids=n=>Array.from({length:n},(_,i)=>i);
function check(n,q,A,B){
  const count=A.map((row,i)=>A.map((_,j)=>row.reduce((s,x,k)=>s+x*B[k][j],0)));
  if(count.some((row,i)=>row.some((x,j)=>x!==(i===j?0:q))))throw Error("multiplicity");
  return [...new Set(ids(n).map(i=>A.reduce((s,r)=>s+r[i],0)+"/"+B[i].reduce((s,x)=>s+x,0)))];
}
const q=2,n=9;
const A=ids(n).map(i=>ids(n).map(j=>+(i!==j&&(Math.floor(i/3)===Math.floor(j/3)||i%3===j%3))));
const B=A.map((r,i)=>r.map((x,j)=>1-x-+(i===j)));
console.log(check(n,q,A,B));
const P=ids(13).map(i=>ids(13).map(j=>+[0,1,3,9].includes((i-j+13)%13)));
console.log(check(13,3,P,ids(13).map(i=>ids(13).map(j=>1-P[j][i]))));
for(let q=1;q<=2000;q++){
  const k=Math.floor(Math.sqrt(2*q)),n=4*q+1,e=[[2*q,2*q]];
  if(k*(k+1)===2*q)e.push([k*k,(k+1)**2],[(k+1)**2,k*k]);
  const act=[];
  for(let a=1;a<n;a++)if(4*q*q%a===0&&a+4*q*q/a<=n)act.push([a,4*q*q/a]);
  if(JSON.stringify(act.sort())!==JSON.stringify(e.sort()))throw Error("area");
}
```
