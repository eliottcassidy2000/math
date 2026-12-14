# A positive-depth prime rib is excluded, not just one-way

This strengthens the local [growing hot-rib result](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md) using [Euler's exact sibling toll](https://github.com/eliottcassidy2000/math/blob/755cf68f7ec813074a7fdd94e805545e9febfdf1/research/gilbreath_high_spine_sparse_budget_20261214.md). The side information, as in the [guarded observer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/075a3f85f7e048b562cbcaab5b194d885c190841/abstract-concepts/gilbreath-guarded-joint-wall-contact-distance.md), must include the actual exterior buds and the first shared seam.

Take a maximal run of at least two consecutive odd primes in a reduced class a mod 2m, with neighboring primes not in that class. In the half-gap triangle on the run and its two exterior gaps, let U be any cap on the top row. Write d_L,d_R for the distances of the two exterior half-gaps to mZ. Both are positive. Then:

- At every positive depth before the first shared seam, the left rib is in [d_L,U−d_L] and the right rib in [d_R,U−d_R].
- The first shared seam is **at most U−d_L−d_R**.
- If a backward-selected larger-parent spine has total budget H<min(d_L,d_R) relative to the same cap U, it cannot visit either positive-depth rib or the first seam. A spine on a larger cone can use the result if U also caps that larger cone. This is strictly stronger than following a rib if it is hit. It does not bound how often a prime-3 wall spine passes through the marked regions.

## Proof

The interior values stay multiples of m. Before meeting each rib reduces modulo m to its seed up to sign, hence its lower bound is d on its own side. At the first positive-depth step the inner parent is a positive multiple of m (a genuine prime gap), and the outer parent is at least d. Both are ≤ U, so their difference is at most U−d. At later steps, let x be the old rib and y the inner sibling. If x≥y, the new rib is at most x≤U−d. If y≥x, the new rib is at most U−d since x≥d. This proves both envelopes. Their first meeting computes |x_L−x_R|, bounded by max(U−d_L−d_R,U−d_R−d_L). The spine starts at U−H or above and never decreases going backward, so the claimed cells are unavailable. At a modulus from the hot-rib theorem with both distance marks >H, this exclusion holds for every run counted there; no new distribution estimate is needed.

There is exact equality in the seam bound on the *actual prime tape*: 33961, 33967, 33997, 34019 are consecutive, with the middle two 7 mod 30. The half-gaps (3,15,11) give U=15 and distance marks (3,4). The first row (12,4) and seam 8 attain 15−3−4. In particular the actual seam loses seven units, even though neither side alone has that mark. A merged orange color loses this distinction.

## Replay

```js
const N=2000000,composite=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++) if(!composite[i])
 for(let j=i*i;j<=N;j+=i) composite[j]=1;
for(let i=3;i<=N;i+=2)if(!composite[i])p.push(i);
const d=x=>Math.min(x%15,15-x%15);
let runs=0,ribChecks=0,seamChecks=0,equality=false;
for(let i=1;i<p.length-1;i++){
 if(p[i]%30!==7)continue;
 let j=i+1;while(j<p.length&&p[j]%30===7)j++;
 if(j-i>=2&&j<p.length&&p[i-1]>30){
  let row=[];for(let k=i-1;k<j;k++)row.push((p[k+1]-p[k])/2);
  const U=Math.max(...row),L=d(row[0]),R=d(row.at(-1));
  if(!L||!R)throw Error("seed");runs++;
  while(row.length>1){
   row=row.slice(1).map((x,k)=>Math.abs(x-row[k]));
   if(row.length===1){
    if(row[0]>U-L-R)throw Error("seam");seamChecks++;
    if(p[i-1]===33961 && row[0]===U-L-R && row[0]===8)equality=true;
   }else{
    if(row[0]<L||row[0]>U-L||row.at(-1)<R||row.at(-1)>U-R)throw Error("rib");
    ribChecks+=2;
   }
  }
 }
 i=j-1;
}
if([runs,ribChecks,seamChecks,equality].join()!=="543,1110,543,true")throw Error("fixture");
```
