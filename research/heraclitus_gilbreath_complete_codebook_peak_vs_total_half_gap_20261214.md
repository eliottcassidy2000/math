# The cheapest full boundary codebook depends on peak versus total gap length

[Cauchy's full-codebook criterion](https://github.com/eliottcassidy2000/math/blob/eb3b315175ef400aebec21f0b19b17ae55582e69/research/gilbreath_one_edge_exact_branch_capacity_actual_prime_octet_20261214.md) says that the left-edge driver of a positive integer right half-gap tape gives all strict sign words at depth d exactly when b_i≥2+Σ_{j>i} b_j. The minimum possible largest top half-gap is 2^d. Here we distinguish the sum of the top half-gaps (physical half-span) from both this peak and the sum of the driver entries.

## A rigid profile at the optimal peak

With peak at most 2^d, the first driver b_0 (also the first top half-gap) must equal 2^d. Every driver inequality is then an equality, so b_j=2^(d−j) for j=0,…,d−1. Any top word a with exactly this driver satisfies
```
v₂(a_j) = d−j .
```
Induct on j. For each of the earlier entries a_i, i<j, the induction gives divisibility by 2^(d−j+1), and it holds unchanged for every cell using only those entries. If a_j were also divisible to that order, the whole depth-j edge would be, contrary to b_j. If its valuation were smaller than d−j, each rightmost cell of this prefix would retain that smaller valuation: subtracting a value divisible by 2^(d−j+1) and taking absolute value cannot change the lower valuation. Its final depth-j edge would again disagree with b_j. This proves the claimed filtration.

In particular each a_j is coordinatewise at least its descending dyadic counterpart. The descending tape is **the unique positive-weighted minimum-span tape among all minimum-peak tapes**, for any strictly positive weights on the original gap positions. This is not uniqueness for the peak alone: (8,4,6) and (8,4,2) both attain the depth-three minimum peak.

## Removing the peak restriction changes the optimum

At depth five the dyadic tape (32,16,8,4,2) has physical half-span 62, but the tape
```
top half-gaps: 35,17,7,1,1
left driver:   35,18,8,4,2
```
has physical half-span **61** and still meets every driver inequality. Its right driver costs more, but its real gap sum is smaller. The exhaustive search below proves uniqueness of the depth-five span minimizer. At depths one through four the minimum spans are 2,6,14,30, so five is the first differing depth.

~~~js
let tested=0;
const results=[];
for(let d=1;d<=5;d++){
 const W=2**(d+1)-2, found=[];
 function go(a,sum){
  if(a.length===d){
   tested++;
   let x=a,b=[];
   while(x.length){b.push(x[0]);x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
   let S=0;
   for(let i=d-1;i>=0;i--){if(b[i]<S+2)return;S+=b[i];}
   found.push([sum,a,b]);return;
  }
  for(let x=a.length?1:2**d;x<=W-sum-(d-a.length-1);x++)go([...a,x],sum+x);
 }
 go([],0);
 const best=Math.min(...found.map(x=>x[0]));
 results.push([best,found.filter(x=>x[0]===best).map(x=>x[1])]);
}
if(tested!==171315||results.map(x=>x[0]).join()!=='2,6,14,30,61'||
 JSON.stringify(results[4][1])!=='[[35,17,7,1,1]]')throw Error('span census');
console.log(tested,results);
~~~

The search is complete below each dyadic span: positivity bounds the residual terms and the driver criterion forces the first entry to be at least 2^d. These are integer tapes, not complete prime banks, and they do not constrain the actual prime-2 wall.
