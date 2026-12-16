# Seventeen growing factors suffice for the three-wrap first-strip bank

The [three-wrap full-order proof](https://github.com/eliottcassidy2000/math/blob/a044b53e72e0c17be7dab987db70a8ef25645f4a/research/weil-collatz-three-wrap-full-order-identification.md) used 30 separately factored narrow-strip products (three per scale) on the first Petersen-shaped layout. Sharing a prime factor across different strips improves the common square radius to **O(M^(16/17))**, for infinitely many actual roots on either rail, with the same wrap cap and one-error identification. This still does not give square-root radius or contradict the [centered quadratic obstruction](https://github.com/eliottcassidy2000/math/blob/4e45664e0763b0667386d0297171d8152ceca3c4/research/fermat-collatz-petersen-lcm-square-306-wraps.md).

## The center groups

For an offset j=0,…,11 at scale i, the product is

    m_i+j = (a_i/b_i)(M+C),   C=(d_i+b_i j)/a_i.

Group products by rational C. A sufficiently large prime can divide two such products at one compatible root only if they share C: clearing fixed rational denominators would otherwise force it to divide a fixed nonzero numerator of their center difference. Conversely if the centers agree, excluding finitely many coefficient primes makes their divisibility one common linear congruence on the root parameter.

For the plus rail the entire list of nonsingleton centers is:
    
    center   site indices (zero based)
       8     0,1,2,8,9
    190/21   1,4,7
    241/26   2,5
    227/27   3,6
      83/9   3,9
      37/6   4,5,6
    343/36   6,9
    139/16   7,8

The minus rail has the exact reflected centers 12−C with the same supports, as seen directly in the affine order formula d'_i=12(a_i−b_i)−d_i gives C'_i(12−j)=12−C_i(j). This maps all displayed shared centers because their listed offsets are in 1,…,11. The minus rail has one further nonsingleton center 5/4, with sites 8,9.

Take all eight shared groups in the displayed table and complete to three products at each site by private centers. The missing counts are (2,1,1,1,1,1,0,1,1,0), so nine private centers and eight shared ones suffice. For example choose the least unused nonnegative offsets at each site; 0 (and 1 at the root) works. Site 6 and site 9 already have three. The same plan works with the reflected eight groups, none of which requires offset zero.

For completeness the minimum number of distinct centers is exactly 17 **in this common-large-prime design**. Given a choice of nonsingleton centers, add up the deficits below three over all sites to count the needed private centers. Enumerate the at most 2^9 choices; the least number of groups plus this deficit is 17 on both rails. Adding a nonsingleton group can only cover the listed sites, so the enumeration is a lower bound even if no stock of private centers is assumed. This does not exclude different factorizations sharing smaller or bounded primes, or a lucky root below the CRT scale.

## Aperture

Choose seventeen distinct primes of size comparable to T, all avoiding the fixed numerators and denominators above and the affine slopes. For each center prescribe its prime to divide one representative product; this makes it divide all products in that center on the resulting root progression. Each congruence on the common root parameter is independent across the seventeen primes. Taking a solution with parameter between the modulus and twice the modulus gives M asymptotic within fixed constants to T^17. The cells (q,(m_i+j)/q) thus have both coordinates O(M^(16/17)). Their products still lie below 4M. Cross-scale separation can still use the diagonal squares in the prior proof. No statement about minimizing the number of reads is involved.

The complete center list and minimum-group check follow from the 120 rational comparisons:
```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],
 [156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const g=(a,b)=>b?g(b,a%b):a;
for(const sign of [0,1]){
 const map=new Map();
 Z.forEach(([a,b,d],i)=>{
   if(sign)d=12*(a-b)-d;
   for(let j=0;j<12;j++){
     const n=d+b*j,h=g(a,n),k=[n/h,a/h].join("/");
     if(!map.has(k))map.set(k,[]);
     map.get(k).push(i);
   }
 });
 const rows=[...map.values()].filter(a=>a.length>1);
 let best=30;
 for(let s=0;s<(1<<rows.length);s++){
   const c=Array(10).fill(0);let k=0;
   rows.forEach((r,j)=>{if(s>>j&1){k++;for(const i of r)c[i]++;}});
   best=Math.min(best,k+c.reduce((r,v)=>r+Math.max(0,3-v),0));
 }
 if(rows.length!==8+sign||best!==17)throw Error("center census");
}
```

This is the [literal CRT lift](https://github.com/eliottcassidy2000/math/blob/0d051b388c1fe12d23d4bf87ffeccb24913f17c8/research/collatz-literal-strip-bank-crt-product-lift.md) after coalescing products that have the same affine center. The grouping does not let two faulty cells share one fault: all thirty products are distinct, and fault tolerance is still at the individual physical report level.
