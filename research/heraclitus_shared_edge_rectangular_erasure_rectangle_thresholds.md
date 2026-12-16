# Rectangular thresholds for located erasures on literal shared edges

This extends [Lagrange's complete-graph triangular law](https://github.com/eliottcassidy2000/math/blob/a25314aeb2a85fab69b82d1a9c0cddeddb92d83f/research/shared-edge-erasures-complete-graph-triangular-budget.md) and separates its friend [the two-batch question](https://github.com/eliottcassidy2000/math/blob/acb09ce3c84efaeec5d6850df3458a0f5f0ee79a/research/shared-edge-complete-two-batch-exact-two-erasures.md). In the literal board for the complete bipartite graph (K_{a,b}), (1≤ a≤ b), the center is all zeros and each rival vertex has ones exactly on its incident edges. An actual edge may be queried at most once. Up to (e) reports are erased at known locations. The decision is center versus any rival, not rival identification. An unerased 1 settles the decision; on the center transcript we must cover every vertex with a live edge.

## All feedback and fixed budgets

Let (d=b-a) and let (k) be the largest nonnegative integer with (k(k+d)≤ e). For (0≤ e<a) the exact budgets are
`F=e+b+k; N=b(e+1)`.
For (e≥ a), erase every edge incident to a vertex on the larger shore and recovery is impossible.

**Upper bound.** While possible, query an unused edge between two uncovered vertices. Every live such edge covers one from each shore. At the first exhaustion of such edges the residual shore sizes are (u,u+d) and all (u(u+d)) internal edges have been erased. Thus (u≤ k). Each residual rival can be covered individually: if still uncovered its queried incident edges were all erasures, and its degree exceeds (e). There are at most (a-u+2u+d=b+u) live queries; add at most (e) erased ones.

**Lower bound.** Initially answer live zero until the count of still-unused edges wholly among uncovered vertices first becomes at most (e). If the algorithm ever makes (a-k) double-cover queries then the remaining shores by that moment have at most (k,k+d) vertices. Hence when the adversary starts erasing, at most (a-k) double covers have occurred. From that point let (A) be the count of those unused internal edges and (E) the unspent erasure budget, maintaining (E≥ A). Erase each internal query; for any other query erase if (E>A), and otherwise answer live zero. No double cover remains possible. Immediately before the last vertex can be covered on this policy the last live query must be a singleton with (A=0) and (E=0) (when (e=0) no expenditure is needed). All (e) erasures therefore count, and total live queries are at least (a+b-(a-k)=b+k).

**Fixed.** Require degree at least (e+1) on every vertex, giving (b(e+1)) from the larger shore alone. Number the larger shore by (j=0,…,b-1) and join it to left vertices ((j+i)mod a) for (0≤ i≤ e). Each left vertex sees at least (e+1) contacts by restricting to (0≤ j<a).

In the balanced case the surcharge changes at the squares (1,4,9,…); unbalanced shores use products (k(k+d)). In particular the first surcharge cannot occur before (d+1) erasures.

## When two batches attain the no-surcharge lower bound

One erasure always admits a two-batch policy matching full feedback. On square boards start with a perfect matching, and patch an erased match by two distinct cross edges to already covered neighbors (possible for (a≥2)). On a nonsquare board start with (b-1) edges covering all left vertices and (b-1) distinct right vertices. If none is erased, send two edges from the unqueried right vertex to handle a possible last-batch erasure. If one is erased, exactly two right vertices are uncovered and at most one left vertex. When such a left vertex exists, attach it to the originally unqueried right; use another left for the right whose edge was erased. This takes exactly (b+1) in the worst case.

For (2≤ e<a), the plain budget b+e is attainable in two batches exactly when e=2 and b≥3a. In particular on K(3,5), two erasures take 7 reads with full feedback but cannot take 7 in two batches.

Proof: let (x) be the opening batch size and assume worst cost at most (b+e). With no opening erasures each unqueried right vertex requires at least (e+1) edges in the final batch. If (x<b), then (h=b-x≥1) and (h(e+1)≤ h+e) force (h=1) and all (x) right endpoints distinct. Erase one opening edge: two right vertices each need (e) further edges, but only (e+1) slots remain. If (x>b), then (x≤ b+e<2b). There cannot be a right vertex of initial degree zero (no-erasure tail would need (e+1)), hence there is one of degree one. Erase its sole opening edge: it needs (e) tail edges but fewer than (e) slots remain. So (x=b), each right vertex has one opening edge, and the available tail size is (e). If a left vertex has opening degree (j≤ e), erase those (j) edges. When (j=0) it needs (e+1) tail contacts. Otherwise the (j) newly uncovered right vertices each need (e-j+1) edges, requiring (j(e-j+1)≥ e) tail slots. None of those edges can hit the uncovered left vertex: all its edges to those (j) right vertices have already been spent. This contradiction proves necessity. To finish the classification, consider an opening covering every right vertex once, allocating at least (e+1) distinct right endpoints to each left vertex. After (r) erasures, all left vertices are covered and (r) right vertices remain. Generally this particular opening needs (r(e-r+1)) tail contacts, which can exceed (e) when (e≥3). For e≥3 the same count with (r=2) shows that no two-batch policy meets (b+e), even on arbitrarily wide rectangles.

Accordingly the final exact equality classification is: (e=0,1) always reach full feedback at the corresponding budget above; (e=2) reaches the plain budget (b+2) iff (b≥3a); and for (e≥3) the plain budget (b+e) is never attained in two batches. For (e=2, b≥ 3a), choose respectively 0, 2, or 2 tail contacts after 0, 1, or 2 erasures, using fresh edges to covered left vertices. The lower bound does not settle all two-batch optima outside equality.

## Exact minimax replay and scope

The recursion on (unused actual edges, uncovered vertices, remaining erasures) gives these all-erasure-budget rows:
`[[2,2,[2,4]],[2,3,[3,4]],[2,4,[4,5]],[2,5,[5,6]],[3,3,[3,5,6]],[3,4,[4,5,7]],[3,5,[5,6,7]],[4,4,[4,6,7,8]]]`.
For each touched unused edge, recurse on a live zero deleting its endpoints and, if possible, an erasure deleting only that edge and one unit of fault budget; take the worse branch, add one, and minimize over edges. Empty uncovered set costs zero, no eligible unfinished edge costs infinity. This is the same physical decision model as the linked complete-graph paper. Here is the complete minimax replay:

```js
for(let a=2;a<=4;a++)for(let b=a;b<=5;b++)if(a*b<=16){
 let E=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)E.push(1<<i|1<<(a+j));
 let A=(1<<E.length)-1,U=(1<<(a+b))-1,M=new Map();
 function f(A,U,F){
  if(!U)return 0;
  let key=((A*(1<<(a+b))+U)*a+F);
  if(M.has(key))return M.get(key);
  let best=Infinity;
  for(let i=0;i<E.length;i++)if((A>>i&1)&&(U&E[i]))
   best=Math.min(best,1+Math.max(f(A^(1<<i),U&~E[i],F),F?f(A^(1<<i),U,F-1):0));
  M.set(key,best);return best;
 }
 for(let e=0;e<a;e++){
  let k=0;while((k+1)*(k+1+b-a)<=e)k++;
  if(f(A,U,e)!==e+b+k)throw Error([a,b,e]);
 }
}
```

The table realized here is a rectangle of independently named contacts. A modular multiplication square transfers to this mechanism only if its available reads really have these incidences and independent erasure locations; repeated values or pooled XORs are not additional edges. The formulas neither price an unverified Collatz measurement nor establish descent.
