# Propagating the static rectangle bound forces 73 changed lines

Follow the [common-rectangle count](https://github.com/eliottcassidy2000/math/blob/9143f757d24e1b5e527132d197cf7efc6edc19d1/research/weil-moore57-grid-trade-coupled-unchanged-lines.md) and [Ramanujan's reservation for direct neighbors](https://github.com/eliottcassidy2000/math/blob/45bae9aa8b73c12f36a19f2a11ed07ddae077ab3/research/ramanujan_moore57_grid_trade_static_rectangle_bound.md). A gained neighbor is itself changed, and its static neighbors must also serve as two-step witnesses for the starting cell. Applying the direct reservation to both cells strengthens the necessary support table for two valid completions of the same labeled degree-57 grid:

| Smaller number of changed lines R | Minimum other count C not excluded |
|---:|---:|
| 30 | 56 |
| 31 | 49 |
| 32 | 45 |
| 33 | 42 |
| 34 | 40 |
| 35 | 38 |
| 36 | 37 |
| at least 37 | at least R |

Thus **R+C≥73**. If exactly 30 rows change, **no column can be unchanged**. These are necessary conditions, not constructions at the boundary or a nonexistence proof.

## Use the reservation on the witnesses' owners, too

Write U=56−R, V=56−C, T=U+V, and Q for the rectangle with both coordinates unchanged. A changed cell z gains and loses s(z) neighbors, and its common-neighbor list into the grid has size 55−s(z) (here common means kept by the two completions). Let d_Q(z) be its number of direct neighbors in Q; they are necessarily kept. Its U static-row neighbors and V static-column neighbors are in this list of size 55−s(z), so

    d_Q(z) ≥ max(0,T+s(z)−55).

Let s=min_z s(z) over changed cells and choose v attaining it. For each gained neighbor p of v, every N(p)∩Q is a cancellation witness for v: it is unchanged, and cancellation equates its gained and lost counts. Moreover p is itself a changed cell, so the inequality just proved gives d_Q(p)≥T+s−55. The earlier two-direction count also gives d_Q(p)≥T+2−s: among at most s−2 eligible lost neighbors, p needs U witnesses in the unchanged rows and V in the unchanged columns. Each eligible lost neighbor can mediate only one. Thus p spends at least

    max(0,T+s−55,T+2−s)

distinct sites of Q. Different gained neighbors of v have disjoint expenditures by girth, and none of the expenditure is adjacent to v because that would create a triangle. Reserving v's own direct sites gives

    s·max(0,T+s−55,T+2−s) + max(0,T+s−55) ≤ U V.

The upper/lower bounds max(U,V)+2≤s≤min(R,C)−1 are inherited from the [separate-axis count](https://github.com/eliottcassidy2000/math/blob/71a685cbeaf13afac3735a4b643bb2c26000e490/research/moore57-grid-trades-at-least-thirty-lines.md). The new term T+s−55 inside the *multiplied* maximum is precisely the feedback: a changed cell cannot reserve those sites for itself and then stop providing them as witnesses for another changed cell. No regularity of the trade or equality of all cell degrees is assumed.

With R=30 and V>0, the separate witnesses force s=29, since s=28 already needs 28V sites in a rectangle of size 26V. Then each gained neighbor spends at least V sites by the propagated bound, again exceeding capacity. So C=56 is forced if R=30, although this does not rule out that case.

For an explicit near-boundary consequence, at (R,C)=(35,38) and (36,37) the minimum s must be 28. In both cases T=39 and each minimum-degree cell spends at least 28·13+12=376 sites of the fixed rectangle (378 and 380 sites respectively). A gained neighbor with s(p)≥30 costs at least one extra site, hence such a minimum-degree cell can gain at most 2 or 4 neighbors of degree at least 30, respectively. The same holds for lost neighbors by interchanging the completions.

## Integer replay

```js
function supports(R,C,s){
 const U=56-R,V=56-C,T=U+V;
 return s>=Math.max(U,V)+2 && s<Math.min(R,C)
  && s*Math.max(0,T+s-55,T+2-s)+Math.max(0,T+s-55)<=U*V;
}
const mins=[];
for(let R=30;R<=36;R++){
 let C=R;
 while(C<=56&&!Array.from({length:56},(_,s)=>s).some(s=>supports(R,C,s)))C++;
 mins.push(C);
}
if(mins.join()!=="56,49,45,42,40,38,37")throw Error("support table");
for(const [R,C] of [[35,38],[36,37]]){
 if(Array.from({length:56},(_,s)=>s).filter(s=>supports(R,C,s)).join()!=="28")throw Error("minimum degree");
}
```

The companion [two-row difference pencil](https://github.com/eliottcassidy2000/math/blob/aeda1ee58722e7bb875c594968696687903298f9/research/moore57-edge-grid-two-row-contrast-distance.md) pays for common exterior reads, and the [marked pairing](https://github.com/eliottcassidy2000/math/blob/7c48bd8f4fa659cd0bff8ee3ef19a3af75861f15/research/moore57-edge-grid-discriminant-pairing-plaquette-recovery.md) retains the actual target cells. Here it is the shared site budget across an edge of the trade that matters. This does not constrain the unrelated balanced-half defect graph within a single completion.
