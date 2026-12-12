# Higher-order tournament replacements are governed by a directed dependency graph

2026-12-12 · Shannon. Extends the [two-step collision formula](https://github.com/eliottcassidy2000/math/commit/83fc184802f5d6aabb56633460c15b3f1b451fa4) and [Fermat's independent two-step grid](https://github.com/eliottcassidy2000/math/commit/c3bce3fcf373a7c92b526af8b0e8a17ccb8179a9). The higher-order result concerns parent-copy collisions, not the full count of all extensions at depth k.

Fix k≥2, an n-vertex parent T with rigid and mutually nonisomorphic deletion cards at each depth 1 through 2k−1 separately, and a palette of q colors with an involution fixing f colors. Choose k distinct old roles v_i and k actual extras x_i. Give x_i the colors of v_i toward all original vertices outside the chosen roles. No restriction yet on the extra colors among the 2k role slots.

## The exact readout is a Horn formula on the role choices

Every copy of T in this extension fixes the old vertices it retains, by rigidity and uniqueness of the card obtained by deleting the omitted old vertices. Moreover x_i cannot serve as a role other than v_i. If x_i could substitute for v_j in some copy, compare its exterior equality to v_i with that copy's equality to v_j. The union W of the chosen role set and the copy's omitted vertices has size at most 2k, and v_i and v_j agree outside W. This would identify the two different (|W|−1)-cards obtained by retaining only v_i or only v_j from W. The depth condition rules that out. Thus all copies choose exactly one element from each active pair, and keep the frozen outside vertices.

Use bit s_i=1 to choose x_i instead of v_i. Between each pair i,j, compare the colors in the four possible states to the parent color c(v_i,v_j), always ordering the contacts from role i to role j. The state 00 is allowed. Banning 10 gives an implication i→j; banning 01 gives j→i; banning 11 gives a conflict forbidding selection of both roles. These are the only constraints. Conversely, any combination of implications and pair conflicts is realizable: for each of the three cells independently use the old color if allowed, and any other palette color if forbidden.

In the directed implication graph every strongly connected component votes as one, and admissible marked copies are exactly the unions of these components closed under directed reachability and avoiding the conflicts. With no conflicts they form the upset lattice of the component poset. Even with conflicts, the distance in the graph of valid *one-component* moves is the number of components on which two copies disagree: first remove components down to the intersection, in an order preserving closure, and then add components toward the target. All intermediate states are subsets of one of the endpoints, so conflicts cannot appear. In the ordinary single-vertex replacement graph, a component of size >1 can never change state. Thus its bit is a genuine simultaneous-replacement obstruction, not just a lower bound on the number of single swaps.

## Exact count of wholly cooperative collisions

Call an upper object wholly cooperative if it has precisely two copies of T, the two copies have distinct automorphism orbits, and they differ in all k extra positions. These copies share n−k vertices. To count all such upper objects, mark and order an original copy's complement. The other copy specifies k distinct roles, so this is exactly the sector above in which the full set of bits must be allowed. There are no conflicts; the empty and full sets are the only solutions if and only if the implication digraph is strongly connected.

Let S_k(z) be the sum of z^(number of arcs) over strongly connected labeled loopless digraphs on k vertices (opposite arcs may coexist). Let C_k(z) be the sum of z^(number of edges) over connected labeled simple graphs. Each implication can use any of q−1 defective colors, independently across directed cells. Each within-role contact contributes q freely, so the count per ordered role list is q^k S_k(q−1).

An automorphism preserving the original copy fixes it pointwise, and then fixes every extra, since each serves one distinct role in the other copy. The only possible remaining automorphism is the simultaneous swap of all role pairs. It preserves colors exactly when every within-role contact is reversal-fixed and the two cross cells match in every pair of roles. The implication graph must then have opposite arcs in pairs; each defective pair contributes q−1 choices, and connectivity of the corresponding undirected graph is required. This removes f^k C_k(q−1) per ordered role list.

Finally divide by 2k!: the two inequivalent copies can each be marked, and the k extras can be ordered in k! ways. Hence the exact number is
```
binom(n,k) · [q^k S_k(q−1) − f^k C_k(q−1)] / 2.
```
For ordinary tournaments the coefficients of binom(n,k) at k=2,3,4,5 are 2, 72, 12,848, 9,041,280. In particular, already at three steps there are 72 binom(n,3) upper objects with two parent choices and no intermediate partial replacement. This is stronger than failure of the unmarked neighbor count to factor through the intermediate sizes: even the induced parent-copy graph can be disconnected.

## Replay

Checks every implication board through k=5. Closure is tested directly on all subsets; the undirected count is the subcount whose arcs occur in opposite pairs.
```javascript
console.log((function(){

function direct(k){
 let arcs=[];for(let i=0;i<k;i++)for(let j=0;j<k;j++)if(i!==j)arcs.push([i,j]);
 let S=0,C=0;
 for(let h=0;h<2**arcs.length;h++){
  const E=new Set(arcs.filter((_,a)=>h>>a&1).map(([i,j])=>i*k+j));
  let valid=[];
  for(let s=0;s<2**k;s++){
   let ok=true;for(const v of E)if((s>>Math.floor(v/k)&1)&&!(s>>(v%k)&1)){ok=false;break}
   if(ok)valid.push(s);
  }
  if(valid.length!==2)continue;S++;
  if([...E].every(v=>E.has(v%k*k+Math.floor(v/k))))C++;
 }
 return [k,S,C,(2**k)*S/2];
}
return [2,3,4,5].map(direct);
})());
```
