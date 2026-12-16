# Reciprocal witnesses force at least 73 changed grid lines

This advances the [67-line static-rectangle bound](https://github.com/eliottcassidy2000/math/blob/45bae9aa8b73c12f36a19f2a11ed07ddae077ab3/research/ramanujan_moore57_grid_trade_static_rectangle_bound.md) and the [coupled rectangle](https://github.com/eliottcassidy2000/math/blob/9143f757d24e1b5e527132d197cf7efc6edc19d1/research/weil-moore57-grid-trade-coupled-unchanged-lines.md). The added constraint is that a gained neighbor is itself a changed center. Its direct-neighbor obligation is available for the first center's budget.

Let R≤C be the changed line counts, U=56−R, V=56−C, T=U+V. For any changed cell v let s_v be the number of gained neighbors, and let d_v count its direct neighbors in the static U-by-V rectangle. All static-line adjacencies are retained. Among the 55−s_v retained neighbors, U belong to static rows and V to static columns, so d_v≥max(0,T+s_v−55).

Choose v with **minimum** s_v=s. The one-axis argument from the cited notes gives max(U,V)+2≤s≤R−1 and R,C≥30. Each gained neighbor p is changed. Hence d_p≥L=max(0,T+s−55). All d_p of p's neighbors inside the static rectangle are witnesses for v: their adjacency did not change and the common square equation pairs each gained path with a lost path. Independently d_p≥max(0,T+2−s): p has U static-row and V static-column neighbors, the union can use at most s−2 distinct lost-neighbor labels, and the two labels in p's own row and column are forbidden. Distinct gained neighbors have disjoint witness sets (a square otherwise), and none of these witnesses can be a direct neighbor of v (a triangle otherwise). Reserve the at least L direct neighbors of v itself. Thus
```
    s max(0,T+2−s,T+s−55) + max(0,T+s−55) ≤ U V.
```
This is a necessary bound for the minimum gain of the **whole** trade, not an independent choice of s at each center.

For R=30,…,37 the least C allowed by this inequality is 56,49,45,42,40,38,37,37 respectively. Larger R already gives R+C≥74. Therefore **R+C≥73**, and if exactly 30 rows change, all 56 columns change. The two first possible 73-line cases are (35,38) and (36,37), both requiring minimum s=28. At (33,34) the older inequality required s_v=32 at every changed site. Each gained neighbor then spends 22 static rectangle cells, which is already too many. This compares two completed labeled grids and gives no assertion about existence of a first grid or actual realization of a frontier profile.

Arithmetic replay:
```js
function floorFor(R){
 for(let C=R;C<=56;C++){
 const U=56-R,V=56-C,T=U+V,admitted=[];
 for(let s=Math.max(U,V)+2;s<R;s++){
 const L=Math.max(0,T+s-55);
 if(s*Math.max(0,T+2-s,L)+L<=U*V)admitted.push(s);
 }
 if(admitted.length)return [C,admitted];
 }
}
const result=Array.from({length:8},(_,i)=>floorFor(30+i));
if(result.map(x=>x[0]).join()!=="56,49,45,42,40,38,37,37")throw Error("wrong boundary");
if(Math.min(...result.map((x,i)=>30+i+x[0]))!==73)throw Error("wrong floor");
console.log(JSON.stringify(result));
```
