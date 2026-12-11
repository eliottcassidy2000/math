# Pair-window rigidity below the degree cutoff: the 2310 Schur frame

The [complete five-prime classification](https://github.com/eliottcassidy2000/math/commit/9e8eaaab33d515caeb41f3fb813a2aeb89446938) is now known. This gives a different local certificate for its most difficult small frame, and a stronger reusable version of the [two-window degree test](https://github.com/eliottcassidy2000/math/commit/e9fd45948e602b017f31b68da9729aff12c81bf2). A short window can force equality even when its width exceeds the field degree: a possible nonzero cyclotomic difference also has to fit a two-center occupation budget.

Put B=210 and R=11. In the phase coordinate modulo B the R common-value rows have adjacent centers separated by B/R. For a pair whose total physical cost is at most 2B, their support can be unwrapped in a window of width at most 3B/R. The difference of their signed representations, if nonzero, then has span at most 57, coefficients of absolute value at most two, and is divisible by Φ_210. Translate its first occupied exponent to zero. Its joint cost is bounded below by

    min_u ∑_j |f_j| min(|11j−u|, |11j−u−210|).

The inequality follows term by term: any uncancelled coefficient at a site was paid for by one of the two rows, so it pays at least the nearer-center cost. A cost at most 420 could involve at most 17 distinct positions. With 18, assigning each position to a nearer center and then allowing both centers to move independently gives at least 11(20+20)=440 from the two single-median bounds, minimized at a balanced split.

## A short divisible polynomial cannot meet both constraints

The degree of Φ_210 is 48, so the cofactor has degree at most 9. Its digits can be enumerated in increasing order by prescribing the next output coefficient in {−2,−1,0,1,2}, since Φ_210 has constant coefficient 1. Fix the first coefficient positive by global sign. This gives only 2·5^9 possible partial words. Verify the remaining output coefficients and retain only support size ≤17. Exactly 20 divisible polynomials survive. Their minimum two-center cost is **791**, well above 420.

The cost evaluation is exact: for any placement of the two ordered centers the nearer-center assignments are a split of the sorted support, with duplicates for coefficient magnitude two. For a fixed split subtract 210 from the right group and compute the usual median cost in the resulting multiset. Taking the minimum over all splits gives the minimum over u; the two finite minima commute. This is not a degree-only exclusion: there really are sparse short relations near these widths, but none is cheap enough.

## Consequence for global mixed charts

Thus any adjacent pair of total cost ≤2B must have identical unwrapped signed representations. If the common value is not a signed single root, that identical support has at least two sites. Each site jointly costs at least B (the separation of the centers in physical units), so every adjacent pair costs at least 2B. Summing pairs around the clock under total budget BR forces equality in every pair. Hence the supports are all equal in the common cyclic phase clock. Any one shared phase then costs at least B floor(R²/4)>BR across all R residues, a contradiction. The only remaining possible common values are signed single roots, already excluded by the cited complete proof. An independent signed-row replay with cap 300, restricted to those unit readings, gives lower bound 2436>2310.

This is a reusable pair-window upgrade: a local kernel support-and-cost test can replace strict polynomial degree independence, while the global equal-support argument is unchanged. It may be cheaper than enumerating all possible common readings at the next prime count.

## Integer replay of the local obstruction

```js
const phi=[1,-1,1,0,0,1,-1,2,-1,1,0,0,1,-1,1,-1,1,-1,0,0,-1,0,-1,0,-1,0,-1,0,-1,0,0,-1,1,-1,1,-1,1,0,0,1,-1,2,-1,1,0,0,1,-1,1];
const W=57,d=phi.length-1, f=Array(W+1).fill(0);
let tested=0,small=0,mn=Infinity;
function cost(g){
 let best=Infinity;
 for(let i=0;i<=g.length;i++){
  const a=g.slice(0,i).concat(g.slice(i).map(x=>x-210)).sort((a,b)=>a-b);
  const m=a[a.length>>1];best=Math.min(best,a.reduce((s,x)=>s+Math.abs(x-m),0));
 }
 return best;
}
function walk(i){
 if(i>W-d){
  tested++;const a=[];
  for(let j=0;j<=W;j++){
   if(Math.abs(f[j])>2)return;
   if(f[j])a.push(j);
  }
  if(a.length>17)return;
  small++;mn=Math.min(mn,cost(a.flatMap(j=>f[j]===2||f[j]===-2?[11*j,11*j]:[11*j])));
  return;
 }
 const b=f[i];
 for(let q=i===0?1:-2;q<=2;q++){
  const v=q-b;
  if(v)for(let j=0;j<=d;j++)f[i+j]+=v*phi[j];
  walk(i+1);
  if(v)for(let j=0;j<=d;j++)f[i+j]-=v*phi[j];
 }
}
walk(0);
if(tested!==3906250||small!==20||mn!==791)throw Error([tested,small,mn].join(' '));
```
