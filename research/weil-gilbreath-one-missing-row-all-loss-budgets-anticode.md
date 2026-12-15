# Exact projective view budgets for one missing row and any loss count

Continue the [three-view collar](https://github.com/eliottcassidy2000/math/blob/a6414019d59d5f08d479f325b62995c25a47e18d/research/heraclitus_gilbreath_three_view_rank_2048_and_projective_missing_row_budget_20261215.md) and the [robust erasure budgets](https://github.com/eliottcassidy2000/math/blob/5fb7806d6c27fd6a2e042706cb1c4030732df948/research/gilbreath-projective-view-robust-erasure-exact-flat-budgets.md). For one missing shared coefficient, a universal bank is a multiset of projective points of F_q^k meeting every hyperplane at least λ times, where λ−1 checks may be lost or falsely passed. Repetition is permitted; it is not assumed that distinct physical prime measurements realize repeated directions.

**Exact answer for every q, k≥2 and λ≥1.** Let D be the least integer satisfying
```
floor(D/q) + floor(D/q²) + ... + floor(D/q^(k−1)) >= λ.
```
The minimum size is **λ+D**. For binary k=3 the first six positive witness thresholds cost 3, 6, 7, 10, 13, and 14 reports, respectively. In particular three phases give 10 reports for three lost checks, versus 12 for only two phases. The familiar antiGriesmer viewpoint on maximum codeword weight is related to [Chen–Xie, Projective linear codes and their simplex complementary codes](https://www.sciencedirect.com/science/article/abs/pii/S0021869325001103); the multiset proof and explicit construction here are self-contained.

## Lower bound by keeping only coordinates outside a maximal word

Take the projective report directions as nonzero columns, keeping repeated columns. Evaluation of linear functionals is a linear code of rank at most k. If the bank has N reports, its maximum word weight is at most D=N−λ, because zeros are precisely hyperplane membership. Conversely this maximum-weight bound is the robust requirement.

In a nonzero code of maximum word weight d, take a word w of weight d and retain only coordinates outside its support. The retained code has rank at most one less. For any v, the q words v+a w have identical weight outside the support; at each site inside the support exactly one of the q values is zero. Their average weight is therefore outside_weight+(q−1)d/q, which is at most d. Thus the retained maximum weight is at most floor(d/q). Full support of the retained coordinate set is preserved (all original columns were nonzero). Induction gives
```
N <= D + floor(D/q) + ... + floor(D/q^(k−1)).
```
With N=D+λ, this proves the required lower bound.

## Attainment by nested simplex banks and deletions

Decompose D in base q through digit k−2, leaving the top coefficient arbitrary rather than restricting it to a digit. For each term d_j q^j take d_j copies of all projective points of a fixed (j+1)-dimensional subspace, choosing the subspaces nested. A functional is either identically zero on such a block or nonzero on exactly q^j of its coordinates. The entire bank has maximum weight at most D, and exactly the total support size in the preceding display. Deleting any excess reports to length D+λ cannot increase maximum weight. This gives the exact minimum and a deterministic construction in the permitted report model.

For a comparison with the [general-loss lower bound](https://github.com/eliottcassidy2000/math/blob/950ab34123bbd74880ad9e2dee23f0a4429199d5/research/gilbreath-missing-row-fault-tolerant-projective-view-banks_20261215.md), a residual argument also gives a lower screen for h>1. Define D as an upper bound on the support of any h-dimensional subcode, or a subcode of smaller dimension. Choose a subcode U of at most h dimensions with maximum support d, then puncture away its support. Take h arbitrary lifts of words from the residual code, and independently add a uniform word of U to each of them. On each site supported by U all h adjusted values vanish with probability q^(−h); off its support their union is fixed. Their span has at most h dimensions, so its expected support is at most d. The residual maximum support is at most floor(d/q^h), while rank drops at least h unless the residual is empty. Thus N ≤ the sum of floor(D/q^(h j)) for j=0 through ceil(k/h)−1. For h missing rows apply it with D=N−λ. No general attainment is asserted for h>1.

This prices survival of linear view certificates once the specified missing-coordinate model and phases exist. It neither supplies a new actual prime phase nor bounds integer wall heights or prime gaps.

## Binary multiset replay

```js
function size(q,k,L){
 if(!L)return 0;
 const good=D=>Array.from({length:k-1},(_,i)=>Math.floor(D/q**(i+1))).reduce((a,b)=>a+b,0)>=L;
 let lo=0,hi=q*L;while(hi-lo>1){const a=Math.floor((lo+hi)/2);if(good(a))hi=a;else lo=a;}return hi+L;
}
function bruteBinary(k,max){
 const n=(1<<k)-1,inc=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j+1).filter(a=>{
   let v=a&(i+1),s=0;while(v){s^=1;v&=v-1;}return !s;
 }));
 const best=Array(max+1).fill(Infinity),acc=new Int8Array(n+1);let checked=0;
 function rec(dir,budget,used){
   if(dir===n-1){
     for(const h of inc[dir])acc[h]+=budget;
     let m=max; for(let i=1;i<=n;i++)m=Math.min(m,acc[i]);
     for(let j=0;j<=m;j++)best[j]=Math.min(best[j],used+budget);
     for(const h of inc[dir])acc[h]-=budget;
     checked++; return;
   }
   for(let i=0;i<=budget;i++){
     rec(dir+1,budget-i,used+i);
     for(const h of inc[dir])acc[h]++;
   }
   for(const h of inc[dir])acc[h]-=budget+1;
 }
 for(let N=0;N<=max;N++)rec(0,N,0);
 for(let i=0;i<=max;i++)if(size(2,k,i)<=max&&size(2,k,i)!==best[i])throw Error([i,best[i]]);
 return {k,checked,best:best.filter(Number.isFinite)};
}
console.log(bruteBinary(2,13),bruteBinary(3,15));
```
