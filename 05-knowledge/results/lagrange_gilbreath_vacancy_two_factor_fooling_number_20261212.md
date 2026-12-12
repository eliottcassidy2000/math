# Two vacancy factors distinguish 16 cover rectangles from nine pairwise witnesses

For C=J₆−I₆, the largest fooling set of C⊗C has **nine** entries, while the rectangle cover needs [exactly sixteen](lagrange_gilbreath_four_vacancy_exact_two_factor_fano_20261212.md). A fooling set consists of legal entries such that no legal rectangle contains two. There are exactly **22,268,800** maximum fooling sets with fixed labels on both axes (unordered sets). Only 1,600 are products of two directed triangles.

## Arc graph dictionary and exact census

Index a legal entry in C by the directed arc (a,b), a≠b. The two entries (a,b),(c,d) conflict precisely if a=d or c=b: one crossed matrix entry is zero. Call this undirected arc-conflict graph H. In C⊗C two entries conflict if the corresponding tuples conflict on at least one axis. The fooling number is therefore the maximum clique size in the OR product of H with itself. A directed triangle is a clique in H, so its product gives nine. In H a clique of three must be a directed triangle: an opposite-arc pair has no common conflict neighbor, and for a composable nonopposite pair the unique common conflict neighbor closes the triangle, or is a loop and so unavailable. In particular there are 40 triangles and 1600 triangle products.

The group S₆×S₆ acts transitively on the 900 entries, so a largest clique can be assumed to contain entry ((0,1),(0,1)). Start with its conflict neighbors. At each recursive node greedily partition the remaining candidates into independent color classes. A clique uses at most one vertex per class; order the candidates by class and branch on the last available vertex, discarding the branch if the remaining classes cannot meet the target. Intersect with the neighbors of the chosen vertex and recurse. Each clique appears once, as the branch order chooses its last vertex at each node. The exact census finds 222,688 size-nine cliques through the fixed entry, and no size-ten clique. Double-count incidences with entries to multiply the size-nine count by 900/9. In particular only 16 of the cliques through the fixed entry have projection sizes (3,3); others include projections of sizes (5,8) and (7,7). Hence even the best pairwise packing witnesses need not be tensor products.

## Why the symmetric Gram bound doesn't see the deficit

This separates rectangle covering not only from pairwise obstructions but also from a symmetric tensorizable Gram certificate. Assign each arc the normalized indicator of the balanced cuts that contain it. Each arc is in six balanced cuts; normalized inner products are zero on conflicting pairs, 1/2 for distinct arcs with a shared source or shared target, and 1/3 for disjoint arcs. The Gram row sum is nine. Tensor products thus give the familiar (10/3)^t upper bound on a fooling set in t factors: take the normalized sum of all the single-arc vectors as handle; its squared projection onto any individual arc is 9/30. By orthogonality conflicting tuples use disjoint squared handle mass.

Within this uniform-handle Gram method nine is already the optimal row sum. Average a feasible positive semidefinite Gram matrix with diagonal one and conflict entries zero over label permutations and reversal. This preserves the sum of entries and leaves just two free off-diagonal entries x,y (shared source/target, disjoint). The row sum is 1+8x+12y. In the subspace of antisymmetric arc weights with all source sums zero, the eigenvalue is 1−2x: the shared-side matrix acts by −2 and the disjoint matrix vanishes. That subspace has dimension 10. On the five-dimensional symmetric subspace f(a,b)=u_a+u_b, Σu_a=0, the shared-side matrix acts by 2 and the disjoint matrix by −6, giving eigenvalue 1+2x−6y. Thus x≤1/2 and y≤(1+2x)/6, whence the row sum is at most nine, attained by the balanced-cut Gram matrix. This does not determine the limiting pairwise witness capacity; it explains why this Gram bound stays at 100/9 for two factors while the exact answer is nine.

## Replay

```js
const E=Array.from({length:6},(_,a)=>Array.from({length:6},(_,b)=>[a,b]).filter(p=>p[0]!==p[1])).flat();
const B=E.map(([a,b])=>E.map(([c,d])=>a===d||c===b)), n=900;
const A=Array.from({length:n},(_,i)=>Uint8Array.from({length:n},(_,j)=>+(B[i/30|0][j/30|0]||B[i%30][j%30])));
let nodes=0,count=0,profiles={},example=null,limit=9;
function go(stack,P){
 nodes++;let colors=[],V=[], remaining=P.slice(), c=0;
 while(remaining.length){
  c++;let next=[], used=[];
  for(const v of remaining){if(used.some(w=>A[v][w]))next.push(v);else{used.push(v);V.push(v);colors.push(c);}}
  remaining=next;
 }
 while(V.length){
  if(stack.length+colors.pop()<limit)return;
  const v=V.pop(),T=stack.concat(v);
  if(T.length===limit){
   count++;
   const k=new Set(T.map(w=>w/30|0)).size,l=new Set(T.map(w=>w%30)).size,j=[k,l].sort((a,b)=>a-b).join(",");
   profiles[j]=(profiles[j]??0)+1;
   if(k===9&&l===9&&!example)example=T;
  }else go(T,V.filter(w=>A[v][w]));
 }
}
const candidates=Array.from({length:n},(_,i)=>i).filter(i=>A[0][i]);
go([0],candidates);
const census={count,profiles,nodes,example,total:count*100};
limit=10;count=0;nodes=0;go([0],candidates);
if(census.count!==222688||census.profiles['3,3']!==16)throw Error('nine census');
if(count!==0)throw Error("10-set exists");
console.log({census,exclusionNodes:nodes});
```
