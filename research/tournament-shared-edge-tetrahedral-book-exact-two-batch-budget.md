# Sharing an edge: exactly one more read with two batches

In the [tetrahedral book](https://github.com/eliottcassidy2000/math/blob/05e285d45098e60fdc8cacf2f8c79c88bd881da5/research/tournament-one-lie-shared-edge-tetrahedral-book.md), k copies of K4 share the poles u,v and have otherwise disjoint private pairs a_i,b_i. Physical comparisons report relative XOR, at most one wrong report, no reread, decide constant versus nonconstant frame. With k≥3 the exact worst-case **two-batch** budget is **3k+2**, whether or not the common edge uv is readable. Full feedback takes 3k+1 and fixed reads take 5k. The two-batch distinction is that all choices in the second batch are made before any of its replies.

## Upper bound

In the first batch read the three-edge paths u−a_i−b_i−v on every page. Two reported ones already exclude the constant frame. With all zeros, the union of these paths is connected and bridgeless, so no nonconstant frame could have produced the all-zero report with one lie. With exactly one reported one, the k−1 zero paths force the actual pole parity to be zero (otherwise at least two of those paths require lies). A nonconstant alternative must have exactly two true breaks, both in the flagged path: one reported, the other hidden by the lie. The remaining pages are constant. Read the two unused chords u−b_i and v−a_i in the flagged page. Under the constant frame both return zero because its lie is already spent. Under any surviving nonconstant alternative its lie is likewise spent, and at least one chord is nonzero, since the poles agree and a private vertex differs. This uses at most 3k+2.

## Lower bound

Suppose a two-batch strategy costs at most 3k+1 and its opener is S. Consider the all-zero first report. For a private vertex w of first degree zero, its singleton cut uses no lie in the first batch, so at least three incident edges must be available in the second. If its first degree is one, the singleton has spent its lie while the constant frame has not, so both remaining incident edges must be in the second. Thus in either case every incident edge must belong to the union of the two batches on this branch.

Call a page *regular* if both private vertices have first degree at least two, otherwise *deficient*. A regular page contributes at least three first-batch edges. A deficient page requires at least four edges in the all-zero branch: if both private vertices have first degree at most one, it needs all five; if only one does, that vertex requires all three incident edges, and the other vertex needs first degree at least two, at most one of which can be among those three. Consequently there is at most one deficient page, and a deficient page must have at least two first edges.

If |S|≥3k, choose a regular page with precisely three first edges. Such a page exists: at most one page can exceed its minimum edge count under the total budget, and k≥3. Its three edges include the middle edge, and both private vertices have first degree two. Report a lone one on the middle edge. The constant frame remains possible, as do either private singleton cuts (their other first hit is the single lie). The second batch needs one unread spoke incident to each of those two private vertices, so needs at least two distinct reads, exceeding the available one.

The only remaining size is |S|=3k−1. There must be one deficient page with two first edges, the other pages regular with exactly three and no common edge queried. The two edges of the deficient page have to form a stub, say u−a−b: any other two omit the middle and leave both private degrees at most one, requiring all five edges on the zero branch, beyond budget. Report a lone one at a−b. The singleton {b} agrees with the first report without a lie, and hence must be distinguished from the constant frame by reading its two remaining edges b−u and b−v. The singleton {a} agrees with that first report after hiding the true break at u−a; both proposed second edges report zero under it, just as under the constant frame that has spent its lie at a−b. Hence a third second-batch edge is needed. This again exceeds 3k+1.

The proof locates a literal batch cost without assuming a Collatz table has these shared physical reads. For k=2 the three-path parity argument above does not apply; the theorem does not price that two-batch case.

## Two pages are already attainable in two batches

For k=2, open with ub, va, ab in the first page. On all-zero replies read all five private-incident edges in the second page. On a sole one at ub or va, use ua, vb, ud, vd, cd (second private pair c,d). On a sole one at ab use ua, vb, vc, vd, cd. These menus do not use the common edge and all have five reads. With at least two reported ones stop. The [full-feedback lower bound of eight](https://github.com/eliottcassidy2000/math/blob/05e285d45098e60fdc8cacf2f8c79c88bd881da5/research/tournament-one-lie-shared-edge-tetrahedral-book.md) then matches this two-batch construction. This verifies the exact small case independently of the k≥3 argument:

```js
const E=[[0,2],[0,3],[1,2],[1,3],[2,3],[0,4],[0,5],[1,4],[1,5],[4,5]]
const S=22, menus=[[0,992],[2,841],[4,841],[16,905]]
const pop=x=>x?1+pop(x&(x-1)):0
for(let v=1;v<32;v++){
 const z=E.reduce((s,[a,b],i)=>s|((((v>>>(a-1)&(a?1:0))^(v>>>(b-1)&1))&1)<<i),0)
 for(const [report,tail] of menus){
  const err=pop((z&S)^report)
  if(err<=1&&pop(z&tail)<3-pop(report)-err)throw Error("ambiguous one-lie transcript")
 }
}
```
