# Open interval of real-weight cubic crossovers by guarded regrouping

2026-12-22. The [ten-site ratio rigidity](https://github.com/eliottcassidy2000/math/blob/5feb4f21ae673ae3c7c1e88faeb64f916a56d169/research/weil-planar-cubic-real-weight-ratio-rigidity-ten-site-classification.md) does not extend to all budgets. A single fixed 36-cubic-site diagram works for **every real 1<U/V<2**, including sqrt(2), the golden ratio, and transcendental ratios. In fact every unequal positive real ratio has a finite full crossover of size O(max(U/V,V/U)). This is the freely weighted model, not actual tournament J or #151.

## The ten-step disjoint-mask guarded exchange

Write A,B for disjoint nonempty activity masks, C=A union B, and subscripts for positive weights. Normalize V<U<2V, r=U−V>0, s=2V−U>0, so V=r+s, U=2r+s. Use the valid split/merge grammar from the earlier note: same-mask split/merge adds weights, disjoint-mask equal-weight split/merge partitions/unites masks. Every line below is one local cubic vertex.

    A_U B_V
    A_r A_V B_V
    A_r C_V
    A_r B_V A_V
    A_r B_r B_s A_V
    C_r B_s A_V
    C_r B_s A_s A_r
    C_r C_s A_r
    C_V A_r
    B_V A_V A_r
    B_V A_U

The key is merging C_r and C_s at arbitrary unequal weights. The temporarily matched guards enable the exact swap without demanding a common unit or recursively treating r/s. This is a formal two-parameter identity for arbitrary positive real r,s.

## Full overlapping three-state box

A genuine heavy-only/light-only/both crossing starts with masks 5 and 6, which overlap in bit 4. Do NOT apply the disjoint-mask compiler directly to these. Split both into singleton masks, apply the above guarded exchange three times, swap same-mask lanes by merge/split, then recombine.

    (U,5),(V,6)
    (U,1),(U,4),(V,2),(V,4)        2 vertices
    (U,1),(V,2),(U,4),(V,4)       10
    (V,2),(U,1),(U,4),(V,4)       10
    (V,2),(U,1),(V,4),(U,4)        2
    (V,2),(V,4),(U,1),(U,4)       10
    (V,6),(U,5)                    2

Total 36. Each local operation preserves each of the three chosen flows, so these are simultaneous witnesses on one physical graph. A strip of adjacent splits/merges is planar, subcubic and acyclic, with alternating terminal labels. Positive unequal terminal weights give U(x−X)+V(y−Y)=0 only for separate equality of the two bit pairs. Zero external word cannot conceal an internal circulation. If parallel arcs occur, subdivide to make the graph simple without changing cubic count. This is a full crossover, not merely an existential separate routing.

For any U/V>=2 take q=floor(U/(2V))+1; split the heavy lane into q equal lanes, each ratio in [1,2). Exchange each with the light lane by the ten-step compiler (or two-step equal-weight exchange) and recombine, costing <=12q−2 per disjoint swap. For 1<U/V<2 take q=1, and reflect for U<V. The full overlapping compiler then costs <=36q. There is no Diophantine assumption or small-scale cutoff. This proves an open ratio interval, not the first budget at which an interval appears.

## Exact replay over two independent symbolic masses

```js
const U=[2,1],V=[1,1],R=[1,0],S=[0,1],add=(a,b)=>a.map((x,i)=>x+b[i]),eq=(a,b)=>a.every((x,i)=>x===b[i]);
let Q=[[U,5],[V,6]],steps=0;
function sums(a){return a.reduce((v,[w,m])=>v.map((x,k)=>add(x,(m>>k&1)?w:[0,0])),[[0,0],[0,0],[0,0]])}
function move(i,j,y){
 let A=sums(Q.slice(i,i+j)),B=sums(y);
 if(j+y.length!==3||A.some((x,i)=>!eq(x,B[i]))||
 y.some(([w,m])=>w.some(x=>x<0)||!w.some(Boolean)||m===0))throw Error("invalid");
 Q.splice(i,j,...y);steps++;
}
function swap(i,a,b){
 const c=a|b;if(a&b)throw Error("overlap");
 move(i,1,[[R,a],[V,a]]);move(i+1,2,[[V,c]]);
 move(i+1,1,[[V,b],[V,a]]);move(i+1,1,[[R,b],[S,b]]);
 move(i,2,[[R,c]]);move(i+2,1,[[S,a],[R,a]]);
 move(i+1,2,[[S,c]]);move(i,2,[[V,c]]);
 move(i,1,[[V,b],[V,a]]);move(i+1,2,[[U,a]]);
}
move(0,1,[[U,1],[U,4]]);move(2,1,[[V,2],[V,4]]);
swap(1,4,2);swap(0,1,2);
move(2,2,[[add(U,V),4]]);move(2,1,[[V,4],[U,4]]);
swap(1,1,4);move(0,2,[[V,6]]);move(1,2,[[U,5]]);
if(steps!==36||JSON.stringify(Q)!==JSON.stringify([[V,6],[U,5]]))throw Error("replay");
```

All three state totals checked at every vertex as coefficient pairs in (r,s); every edge weight has nonnegative coefficients and at least one positive coefficient, so the full open interval is rigorously covered.

Three archive roots:
- [Guarded XOR swap bank](https://github.com/eliottcassidy2000/math/commit/8c5bbca0cc5dd7117ca94b2094d3a5d45131146f): retain and return your auxiliary guards in a named exchange.
- [Two guarded Gilbreath swaps at span104](https://github.com/eliottcassidy2000/math/commit/697d4d1882f5a79cbd79ddfc5722095f10440f14): a shared seam permits paired local changes without treating all guards as independent. Here C_r+C_s recombines unequal widths.
- [Pell interval-split packing](https://github.com/eliottcassidy2000/math/commit/eb73520e8fd926e5352cd7624012b5fc77075559): a separated-child grammar can be optimal within its restriction but miss cross-cancellation. Our regrouping across children is the irrational escape from common-unit decomposition and Euclidean recursion.
