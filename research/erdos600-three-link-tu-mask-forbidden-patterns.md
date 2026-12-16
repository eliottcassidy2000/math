# Two forbidden mask triples and quadruples for three-link balancing

Fix a row class lying in all three footprints. Let S⊂{0,…,7} be the distinct masks of the opposite classes, and demand exactly the whole-row budget and the three individual link budgets (singleton block budgets may be included, but no other union budgets here). Then universal balanced lifting of this class fails **iff S contains {3,5,6} or {1,2,4,7}**. Repeated masks neither help nor hurt. The result also applies to column classes with the shores exchanged.

The class incidence matrix has one row of ones and three bit-coordinate rows. By the [universal TU criterion](https://github.com/eliottcassidy2000/math/blob/86755539b4061dc5c8a33213a7ccee633f61442e/research/erdos600-balanced-block-lift-total-unimodularity-boundary.md), inspect the square minors. Minors through size two are 0 or ±1, as are three-row minors containing the row of ones (subtract a column, then they compute planar doubled triangle area in the unit square). Among the three-bit-only minors, the only absolute determinant two is the three even-weight nonzero masks {3,5,6}. Among four-row minors the only bad sets are {0,3,5,6} and {1,2,4,7}, the two parity tetrahedra. The former has the bad triple already; the latter does not. The small enumeration is below. Units as additional constraint rows cannot create nonunimodularity, by expansion along such rows. Classes belonging to fewer than three footprints have at most two bit-coordinate rows after deleting zero rows and are always TU for these budgets.

The second obstruction is invisible if the total-row budget is dropped: the four odd masks have a *good* three-link bank. Put one extra hole in each of the four singleton columns and take two equivalent physical rows. Each link requires one extra per row. These three requirements force each of the three singleton masks to go to the opposite row from mask 7, giving row totals 3 and 1. The required total balance 2 and 2 is impossible. This is the whole-row version of the [two-row witness](https://github.com/eliottcassidy2000/math/blob/5474811160b9adc8fdae577dd9fca3518f857e60/research/erdos600-two-row-witness-for-every-nontu-budget.md). If the forbidden patterns are absent on both shores, the existing block-lift theorem gives simultaneous physical margins for these specific budgets; if present, a given numeric instance might still be feasible.

```js
const det=a=>a.length===1?a[0][0]:a[0].reduce((s,v,i)=>s+v*(-1)**i*det(a.slice(1).map(r=>r.filter((_,j)=>i!==j))),0);
const comb=(a,k)=>k===0?[[]]:a.flatMap((x,i)=>comb(a.slice(i+1),k-1).map(y=>[x,...y]));
const masks=[0,1,2,3,4,5,6,7];
for(const k of [3,4]){
 const found=comb(masks,k).filter(J=>{
  const A=[1,2,4].map(b=>J.map(x=>Number(Boolean(x&b))));
  if(k===4)A.unshift(J.map(()=>1));
  return Math.abs(det(A))>1;
 });
 if(JSON.stringify(found)!==(k===3?'[[3,5,6]]':'[[0,3,5,6],[1,2,4,7]]'))throw Error(found);
}
```
