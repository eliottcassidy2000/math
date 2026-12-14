# Hand ceilings for nine through sixteen simple-support parents

Let a support carrier be a simple graph with no triangle and no K_(2,3). The exact maxima at orders 9 through 16 are **14, 17, 20, 24, 27, 31, 35, and 40** edges. At order nine there are exactly three extremal charts up to isomorphism. This extends [Euler's seven- and eight-parent proof](https://github.com/eliottcassidy2000/abstract-structures/blob/792cadd0fc0244acae32b0123e83744a10ee8839/abstract-concepts/open-wedge-constraint-matching/small-support-ceilings-without-enumeration.md). This carrier theorem feeds the Erdős #151 incidence ledger but does not settle that conjecture.

## One four-label chart

At a maximum-degree vertex v put A=N(v) and B=V−(A∪{v}). The former is independent. Each b in B uses at most two labels in A, or else v and b have three common neighbors. Call b *full* if it uses two. Adjacent vertices of B use disjoint label sets (no triangles). The two labels of every full vertex are unique among full vertices: a repeated pair would already have v as a third common neighbor. When |A|=4, adjacent full vertices therefore use complementary label pairs. In particular **the full vertices induce a matching**, since along a full length-two path the two ends would repeat a pair. This is stronger than counting two labels per vertex.

Let t be the A–B edge count and q the number of edges of B. The total is |A|+t+q.

## Order nine and the three equality cases

If maximum degree is at most three, the count is at most 13. If it is at least five, the independent-neighborhood bound Δ+2|B|+floor(|B|²/4) is at most 13. Thus only Δ=4 matters, with four vertices in B.

If B has four edges it is a square. An A vertex can see neither consecutive sites (triangle) nor opposite sites (which already have two common neighbors along the square), so t≤4. When q≤3, having at least 15 edges would require q=3,t=8; all four sites would be full and could not carry three edges among them. Hence there are at most 14.

For equality:
1. **q=2,t=8.** B is a two-edge matching. The four label pairs consist of two distinct complementary pairs of pairs. Up to relabeling use 12,34 at the ends of one edge, and 13,24 at the ends of the other.
2. **q=3,t=7, B a star.** Its center is the unique site with only one label. A full center would make two of its full leaves have the same complementary pair. Use label 1 at the center and 23,24,34 at the leaves.
3. **q=3,t=7, B a path.** The singleton site must be internal, or else three consecutive full sites would remain. The four label sets in order may be taken as 24,1,23,14. Up to reversing the path and relabeling, this is forced by complementarity on the full edge and by the two other full sites avoiding the singleton.

All three are admissible by the explicit common-neighbor check below. The first has just one degree-four vertex. Each other chart has two, and the complement of the closed neighborhood at either degree-four vertex induces a star in the second chart and a path in the third. Thus they are nonisomorphic.

## Order ten

For Δ≥5 the neighborhood bound gives at most 17. For Δ≤3 it gives at most 15 by the degree sum. At Δ=4, B has five vertices. It has at most five edges, since six in a triangle-free five-vertex graph forces K_(2,3) by Mantel. To reach 18 would require either q=4,t=10 or q=5,t≥9. The former contradicts the full-induced matching. The latter leaves at most one nonfull vertex. A triangle-free five-vertex graph with five edges is C5 or C4 with a leaf, since it is connected and unicyclic. In either case deleting any single vertex leaves a length-two path, again contradicting the full-induced matching. Hence the ceiling is 17.

A witness has B={5,6,7,8,9} on the tree with edges 5–9,6–9,7–8,8–9. Its label sets in that order are 12,13,14,23,4.

## Order eleven

For Δ≥5 the neighborhood bound is at most 20: when Δ=5 use q≤5 on the five vertices of B, and higher Δ only decreases the bound. Maximum degree at most three gives at most 16. At Δ=4 there are six sites in B, and q≤7 by the [six-parent bound](https://github.com/eliottcassidy2000/math/blob/21ac6008c7335220c75159946f144d2636a5d1cb/research/hadamard_erdos151_unmarked_center_order44_20261214.md). To reach 21 requires q+t≥17.

* If all B sites are full, then q≤3. If only one site is not full, its B-degree is at most three when it has one A label, or four with no labels. B minus that site has at most two edges. Neither possibility achieves q+t≥17.
* So there are exactly two singleton sites x,y and q=7,t=10. The four full sites induce at most two matching edges. If x,y are adjacent, both have B-degree three, the two full edges form a matching, and x,y each see two full sites. Their full-neighbor sets are disjoint and each uses one endpoint of each matching edge. Write a for x's singleton label. Every full neighbor of x avoids a, so its matching partner, a neighbor of y, uses a. Then x and that partner have three common neighbors: y, the matching endpoint through x, and the label a. Contradiction.
* If x,y are nonadjacent, at least one has B-degree three. Its three full neighbors use all three pairs avoiding its singleton label. Hence only the fourth full vertex can belong to a full edge: there can be at most one such edge. To achieve q=7 both singleton sites must then have B-degree three. If their singleton marks agree, their full neighborhoods agree and give three common neighbors. If they differ, their full triples have at least two sites in common because there are only four full vertices. But only one label pair avoids both distinct marks. Again impossible.

A witness has B={5,6,7,8,9,10}, link edges 5–10,6–9,7–8,7–10,9–10 and in that order label sets 12,13,14,23,24,3. It has 4+5+11=20 edges.

## Orders twelve through sixteen: the five-label chart is Clebsch

The ceilings continue with **24, 27, 31, 35, and 40** at orders 12 through 16.

For Δ≤4 use the degree sum. For Δ≥6, the bound Δ+2|B|+ex(B) gives no larger result at these sizes: at Δ=6 use the already proved ceilings on five through nine vertices, giving at most 21,25,29,34,38 respectively. At Δ≥7 the original neighborhood bound using Mantel already suffices (it decreases with Δ). Thus only Δ=5 remains. Each full site uses a distinct pair of five labels. Adjacent full sites use disjoint pairs, so the full graph embeds as a subgraph of the Petersen graph on the ten two-subsets. Deleting three sites from this cubic triangle-free graph leaves at most eight edges; deleting two leaves at most ten, with equality only if the deleted pair is adjacent; deleting one leaves twelve.

* **n=12.** The six-vertex bound q≤7 and t≤12 give at most 24.
* **n=13.** Reaching 28 would require t=14 and q=9. Then all seven sites in B are full, while their seven Petersen labels carry at most eight edges.
* **n=14.** On eight sites q≤12. In fact any 12-edge carrier on eight sites is cubic: a degree-four root would need its three remaining sites to be full against its four independent neighbors, with two edges among those three, contradicting the full-induced matching. A degree of at least five is excluded by Euler's original neighborhood bound. Now t=16 gives q≤10 by the Petersen chart; t≤14 gives t+q≤26. At t=15 there is one singleton site. If q=12 the carrier is cubic and the seven full sites would need nine internal edges, impossible by the Petersen chart. This proves the bound 31.
* **n=15.** Reaching 36 would require either t=18 and q≥13, or t=17 and q=14. The first has nine full labels and at most twelve edges. In the second, the nine-site extremal classification above forces the singleton to be the sole degree-four site of B: full sites have B-degree at most three at global degree five. The other eight sites induce ten edges, so their labels form the Petersen graph minus an adjacent pair, say 12 and 34. The four neighbors of the singleton are exactly the four full sites that have degree two in this restricted Petersen graph, with labels 35,45,15,25. Together they use every label, leaving none for the singleton. Contradiction.
* **n=16.** Maximum degree five alone bounds the edge count by 40.

All five upper bounds are attained inside one graph. Take the center, its five independent neighbors, and ten pair-sites, with edges between disjoint pair-sites and between a pair-site and its labels. This is the Clebsch graph. It has 40 edges. Triangle-freeness is immediate from the adjacencies. Two labels share the center and their unique pair-site. Two different pair-sites with a common label have that label and the complementary pair of their union as common neighbors; disjoint pair-sites have none. A label and a nonincident pair-site have two shared pair-neighbors, and an incident pair-site has none with that label. The center and each pair-site share its two labels. Thus there is no K_(2,3). Delete respectively a four-cycle (center, 1, 12, 2), the path (1, center, 2), the edge (center, 1), one vertex, or nothing. Since Clebsch is five-regular these leave 24, 27, 31, 35, and 40 edges.

## Witness check, and use in the contact count

The following checks only the explicit witnesses, not a search or the upper bounds.

```js
function check(B,labels,expected){
 const n=5+labels.length,A=Array.from({length:n},()=>Array(n).fill(0));
 const add=(i,j)=>{A[i][j]=A[j][i]=1};
 for(let i=1;i<=4;i++)add(0,i);
 B.forEach(([i,j])=>add(i,j));
 labels.forEach((s,i)=>[...s].forEach(x=>add(i+5,+x)));
 let e=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  e+=A[i][j];
  const c=A[i].reduce((s,m,k)=>s+m*A[j][k],0);
  if(c>2||A[i][j]&&c)throw Error("forbidden");
 }
 if(e!==expected)throw Error("count");
}
check([[5,6],[7,8]],["12","34","13","24"],14);
check([[5,6],[5,7],[5,8]],["1","23","24","34"],14);
check([[5,6],[6,7],[7,8]],["24","1","23","14"],14);
check([[5,9],[6,9],[7,8],[8,9]],["12","13","14","23","4"],17);
check([[5,10],[6,9],[7,8],[7,10],[9,10]],["12","13","14","23","24","3"],20);
```

In the [full-link contact bound](https://github.com/eliottcassidy2000/math/blob/29c0768aeedf43bc53cc43414b6611031b07353e/research/erdos151_actual_contact_mixed_link_credit_and_tight_mate_slots_20261214.md), the simple support count is at least w²/2−3w+G. If G≥1 and at least nine simple mates are forced, the small ceilings rule out w=9,10,11 and Mantel rules out w≥12. At G=0 only the three order-nine extremal carriers can survive in this range: w≥10 is impossible, with the w=12 equality ruled out by the six-support obstruction. In a [typed residual mixed cut](https://github.com/eliottcassidy2000/each-problem/blob/254cc1c03f0036cc20b0fd4af32e3114fe847390/erdos-151/typed-shadow-residual-mixed-flow.md), these charts can be reserved before sending any mixed flow. Use [Hadamard's common-partner independence rule](https://github.com/eliottcassidy2000/math/blob/d574d28f7306071344157f9c50521eda8256639c/research/hadamard_erdos151_two_isolates_shadow5_one_leaf_20261214.md) when testing a nonsimple support against a chosen extremal chart. No claim that the type constraints are sufficient for realizing an obstruction.

## Archive draws

* [Odd-prime Pascal carry Smith form](https://github.com/eliottcassidy2000/math/blob/09a8528fadd4bde007f727341559dfc9695433fa/05-knowledge/results/hardy_pascal_carry_odd_prime_smith_form_20261212.md): the same nominal degree cap can contain different local types; here full pairs and singleton labels must remain separate.
* [Pythagorean graph boundary state](https://github.com/eliottcassidy2000/math/blob/09a8528fadd4bde007f727341559dfc9695433fa/05-knowledge/results/graph_pythagorean_20261018_inheritance.md): keep the attachment condition with the piece after a geometric decomposition. Here a 2-subset of four ports comes with a unique complementary 2-subset.
* [Fano moves and surface-flow quotients](https://github.com/eliottcassidy2000/math/blob/09a8528fadd4bde007f727341559dfc9695433fa/05-knowledge/results/geometry_flow_obstructions_20261004.md): two objects can have the same margin vector but different admissible lifts. The two degree-equivalent nine-site charts are distinguished by their residual link.
