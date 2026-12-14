# The dense fold difference set has exactly as many holes as the sparse order has differences

[The two orders and their zero digits](https://github.com/eliottcassidy2000/math/commit/7c99696e319ee1a58d687e617da273761ad4926d) · [Related base-eight carry counts](https://github.com/eliottcassidy2000/math/commit/15ff9b0cb6d074d646d030affe77fcfda054dd5d) · [Atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4930909739e5e82141da1f17291cf5af025aa5cd).

Let B=N+4, N=2^r and r≥3. The rich scaled zero bank has positive digits Z={1,3,…,N−1,N+3}; ascending order has only Q=B−1. Both use the same driver multiset. For k scales, take differences of the original **positive** zero banks and divide all differences by two. The exact counts are
```
rich: B^k−3^(k−1),      ascending: 3^(k−1).
```
The rich bank has B^k−1 integer points in its difference hull, so its missing positions in that hull number 3^(k−1)−1. Counting against the natural B^k normalizing mass, the rich deficit equals the entire sparse count. The reflected rich bank, before restricting to positive first digits, has 2B^k−3^k distinct half-differences.

## A three-child recursion for the reflected holes

For the signed digits D=±Z, the half-difference digits E=(D−D)/2 are every integer from −Q to Q except ±(B−2). Indeed the central odd block provides half-differences through N−1, extreme-versus-central gives 2 through N+1, and the two extremes give N+3. Let A_k be the radix-B half-difference sums over k scales and H_k the holes in [−(B^k−1),B^k−1]. Then
```
H_(k+1) = {Bh−2,Bh,Bh+2 : h in H_k} union {−(B^(k+1)−2), B^(k+1)−2},
H_0 = empty.
```
For x=Ba+u with 0≤u<B, ordinary digits u or u−B use coarse address a or a+1. Only residue 0 is forced to a by the ordinary digit range; residue 2 is also forced to a, because 2−B is missing; residue B−2 is forced to a+1. Other residues have both options. The holes are isolated by induction, so no interior two-option residue fails. At each end, the sole extra loss is one below the extreme, where the forced coarse address is out of range. This gives the recursion; distinct children are separated by at least two. It yields |H_k|=3^k−1. Also every positive hole exceeds B^k/2, by the same recursion, and every negative hole is its reflection.

## Keep only the original positive entrance bank

At the leading position the allowed half-differences are now every integer from −K to K, K=B/2−1. This follows from taking differences within Z alone: the lower odd block covers up to (N−2)/2, and the extreme-to-low differences cover 2 through (N+2)/2. The full positive-bank difference set is the union of shifts jL+A_(k−1), −K≤j≤K, L=B^(k−1). At any overlapping pair of neighboring shifts no site is missed by both. That would need two holes in the tail separated by L, but a positive hole is strictly above L/2 and a negative hole strictly below −L/2. Hence only the outer positive and negative tail holes survive at the respective ends. The hull is [−(B^k/2−1),B^k/2−1], with B^k−1 integer points; subtract 3^(k−1)−1 to get the formula.

For the sparse word the leading digit is fixed and cancels. At every smaller scale the half-difference digit is −Q,0,Q, with no carries or collisions (the highest first discrepancy Q outweighs the smaller tails). Thus there are 3^(k−1) possibilities. In the normalized infinite limit the rich positive difference set is exactly [−1,1]: the signed half-difference digits have gaps at most two, so their first-level hull intervals cover the full hull; the contiguous leading digits then join the positive-bank intervals. The sparse difference set has dimension log_B 3. More generally the j-fold sum of the reflected sparse bank is an interval exactly from j=Q onward: its translated hull intervals first touch when j≥Q. Before that they are disjoint and the dimension is log_B(j+1).

These statements are for supplied fold words. Replay independently checks the hole recurrence and both positive and reflected counts at 14 radix-depth choices.
```js
let checks=0;
for(const B of [12,20,36,68]){
 const Q=B-1,Z=Array.from({length:(B-4)/2},(_,i)=>2*i+1).concat(Q);
 const D=Z.concat(Z.map(x=>-x)), E=[...new Set(D.flatMap(x=>D.map(y=>(x-y)/2)))];
 let tail=new Set([0]),holes=new Set();
 for(let k=1;k<=(B<=20?4:3);k++){
  const L=B**(k-1),K=B/2-1;
  const zz=new Set(Array.from({length:2*K+1},(_,i)=>i-K).flatMap(j=>[...tail].map(x=>j*L+x)));
  if(zz.size!==B**k-3**(k-1))throw Error('positive count');
  tail=new Set([...tail].flatMap(h=>E.map(d=>B*h+d)));
  holes=new Set([...holes].flatMap(h=>[-2,0,2].map(d=>B*h+d)).concat([B**k-2,2-B**k]));
  if(tail.size!==2*B**k-3**k||holes.size!==3**k-1||[...holes].some(h=>tail.has(h)))throw Error('signed count');
  checks++;
 }
}
console.log(checks);
```
