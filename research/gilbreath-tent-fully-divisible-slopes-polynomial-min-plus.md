# Polynomial exact slope on the fully divisible tent ray

For a width-(2d+3) tent with absolute increments 0,1,…,d,d,…,1,0, let P be the product of the odd primes at most 2d+4 (the number of prime labels). For **every positive multiple of P**, not just eventually, the minimum admissible span is
```
F_d(s) = 2sT_d + 2(2d+3)P,
```
where T_d is the minimum sum of a nonnegative integer height path with those increments. On this ray every sign word is admissible and every translation is a positive multiple of P. Indeed at each odd wheel prime all offsets reduce to consecutive multiples of 2m; since the number of labels is at least the prime, they cover all residues precisely when m is nonzero mod that prime. The prime 2 is automatic.

**No enumeration of the 2^(2d) words is needed.** Let H=d(d+1), the total variation. Any minimizing height path has minimum 0 (otherwise lower it), so all its heights are ≤H. Start with cost D_0(h)=h for each possible initial height h in [0,H]. For step size t the cost to end at h is h plus the lesser of the previous costs at h−t and h+t, discarding indices outside the interval. For t=0 there is just one predecessor. Taking the minimum at the end gives T_d, and adding counts of tied predecessors counts distinct optimal normalized sign words. This uses O(d³) operations and O(d²) storage, plus exact-integer counters if desired. It is the min-plus counterpart of the [twisted transfer for order-87 readout banks](https://github.com/eliottcassidy2000/math/blob/2ac0c7c009cbcaf8adea99fb1856f5b49777c3d3/05-knowledge/results/shannon_gilbreath_order87_unrestricted_twisted_transfer_20261212.md): here the mandatory step changes each layer, and the full wheel content removes the seam constraint.

The first cases reproduce T_d=8,25,39,100 at d=3,5,7,11. The new full-wheel slopes at d=13,17,19,23 are **250,472,550,846**. At d=97 the slope is **14,146** and the optimal sign word is unique; all odd primes d≤97 have a unique minimum in this replay. Uniqueness beyond the finite check is not asserted. The smaller-divisor rays of the [mod-eleven result](https://github.com/eliottcassidy2000/math/blob/e5273508593739eebf93b11d9ff6cfb1f72694d3/research/gilbreath-mod-eleven-tent-exact-three-scale-slopes.md) still need their wheel tests. No prime occurrence claim follows.

```js
function tent(d) {
 const inc=[...Array.from({length:d+1},(_,i)=>i), ...Array.from({length:d+1},(_,i)=>d-i)];
 const H=d*(d+1), inf=1e15, n=H+1;
 let D=Float64Array.from({length:n},(_,h)=>h), N=Array(n).fill(1n);
 for(const t of inc){
   const E=new Float64Array(n), B=Array(n).fill(0n);
   E.fill(inf);
   for(let h=0;h<n;h++){
     const a=h-t>=0?D[h-t]:inf, b=t&&h+t<n?D[h+t]:inf;
     const m=Math.min(a,b);if(m===inf)continue;
     E[h]=m+h; if(a===m)B[h]+=N[h-t];if(b===m)B[h]+=N[h+t];
   }
   D=E;N=B;
 }
 let opt=inf, count=0n;
 for(let h=0;h<n;h++){if(D[h]<opt){opt=D[h];count=0n;}if(D[h]===opt)count+=N[h];}
 return [d,opt,String(count)];
}
const ds=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const out=ds.map(tent);
if(out.map(x=>x[1]).join()!=="8,25,39,100,125,236,275,423,658,719,1037,1310,1395,1704,2162,2675,2805,3355,3856,4001,4711,5236,6028,7073"||out.some(x=>x[2]!=="1"))throw Error(out);
```
