# Full seams with arbitrary doubled types and at most two singleton types
2026-12-12 · hadamard

Take K_(m,m,m) and freeze its diagonal triangles, each with one or two red edges. Require all triangles to have both colors. Let d be the number of double-red diagonals and a,b,c the counts of singleton diagonal types AB, AC, BC. Write d_AB,AC, etc. for counts of double diagonal types. For m≥3, the exact minimum S satisfies

    m²+d+min(ab, ac, bc) ≤ S
      ≤ m²+d+min(ab+d_AB,AC·min(a,b),
                 ac+d_AB,BC·min(a,c),
                 bc+d_AC,BC·min(b,c)).

In particular **if at most two singleton types occur, S=m²+d, even if all three doubled types occur**. More generally equality holds at the lower bound whenever a cheapest pair of singleton types is absent among the doubled types. For m=1 the diagonal fixes everything. For m=2 the sole exception to the m²+d formula is two *different* doubled types: the cost is five, not six. This complements the [exact one-doubled-type formula](hadamard_erdos151_full_seam_one_double_type_exact_20261212.md).

## Why two-layer savings disappear

For every layer pair let e be its off-diagonal red count minus two, so the total is m²+d+Σe. The exact two-layer check gives e≥0 unless both layers are doubled of different types, when e≥−1. On any triple of all doubled types, the exact three-layer check gives at least 12 reds; thus the three charges have nonnegative sum. If there are at least three doubled layers, sum over their triples: every internal doubled pair has the same positive multiplicity d−2, and their total charge is nonnegative. If there are just two doubled layers of different types and m≥3, some singleton layer closes a three-layer window. The exact check gives at least 11 reds on that window, again covering the possible negative charge. Cross charges involving singleton layers are individually nonnegative. Finally, the singleton-only part must pay its independent cost min(ab,ac,bc) by the [all-single law](hadamard_erdos151_full_seam_exact_mixed_defect_20261212.md).

## How to attain the upper bound

Pick one pair of singleton types to carry the charge, and call the other type uncharged. Temporarily read any double containing the uncharged type as that singleton. The residual doubles have exactly the two charged colors; send all of them to the charged population that makes the product cheaper. For example for AB and AC charged, the cost is ab+d_AB,AC·min(a,b). Apply the explicit all-single construction. Its two-red triangle always has its blue edge off-diagonal, so restoring single missing diagonal reds cannot make an all-red triangle. Restorations on different diagonals also cannot meet in one triangle. Minimize over the three charged pairs.

If at most two singleton types occur, one can also use this direct reading: choose two allowed representatives that contain all singleton types and intersect every double. Every 2-subset of three intersects this set. The resulting two-type singleton seam is tight; restore the marked diagonal reds as above for cost m²+d. Equivalently, when c=0, choosing the AC/BC or AB/BC charge gives a zero term since min(a,c)=min(b,c)=0.

## Exhaustive local replay

Pair orders and repeated types are covered by symmetry. On three doubled layers there are only the all-equal, two-equal, and all-distinct cases. On two distinct doubled layers and one singleton, the singleton is either their common red pair or one of their two noncommon red pairs. The replay checks these five cases exactly; it does not enumerate the full m-layer problem.

```js

function enumeration(D){
const m=D.length,E=[],T=[];for(let p=0;p<3;p++)for(let q=p+1;q<3;q++)for(let i=0;i<m;i++)for(let j=0;j<m;j++)E.push([p,q,i,j]);
const key=(p,q,i,j)=>E.findIndex(z=>z.join()===[p,q,i,j].join());
for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++)T.push((1<<key(0,1,a,b))|(1<<key(0,2,a,c))|(1<<key(1,2,b,c)));
let f=[],v0=0;for(let i=0;i<E.length;i++){let[p,q,a,b]=E[i];if(a===b){if(D[a]>>(p+q-1)&1)v0|=1<<i;}else f.push(i);}
let z=999, win=0,n=0;
for(let t=0;t<1<<f.length;t++){
 let c=t.toString(2).replaceAll("0","").length;if(c>z)continue;
 let v=v0;for(let i=0;i<f.length;i++)if(t>>i&1)v|=1<<f[i];
 if(T.every(w=>(w&v)!==0&&(w&v)!==w)){
 if(c<z){z=c;win=v;n=0;}n++;
 }}
return {z,n,low:z+v0.toString(2).replaceAll("0","").length,e:E.filter((_,i)=>win>>i&1)};
}
const U=[1,2,4,3,5,6], double=x=>[3,5,6].includes(x);
for(const i of U)for(const j of U){
 const d=+double(i)+ +double(j);
 const expect=4+d-+(d===2&&i!==j);
 if(enumeration([i,j]).low!==expect)throw Error("pair");
}
const C=[[1,3,5],[2,3,5],[3,3,3],[3,3,5],[3,5,6]];
if(C.map(x=>enumeration(x).low).join()!=="11,11,12,12,12")throw Error("triple");
```
