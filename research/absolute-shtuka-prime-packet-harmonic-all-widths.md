# Harmonic prime-packet packing is sharp at every fixed width

Extend [the common-prime chart packing](https://github.com/eliottcassidy2000/math/blob/5aaa8232aecd80ce177ea2e22eaca7811ce07075/research/absolute-shtuka-common-puncture-bank-prime-packet-packing.md) and [Euler's sharp construction through width 23](https://github.com/eliottcassidy2000/math/blob/2c8da2d7d7735bc82f5568da566fe5784af76a63/research/absolute-shtuka-prime-packet-harmonic-sharp-width-23.md). For every fixed earlier-slot capacity r, the volume bound H_r/r is attained in the prime-packet linear program. Consequently the stagewise common chart budget at Newton order k is (H_r/r+o(1))k/log k. This does not apply to unrestricted banks mixing different Newton orders.

For j<r let v_j=1/(j(j+1)); v_r=1/r. The r-packets fill charts on their own. For every r/2<j<r, pair each j-packet with a complementary (r−j)-packet. Supplies suffice by monotonicity, and each complement is used by only one j. Now all remaining sizes are at most r/2. Group equal sizes j≥2 in bunches of floor(r/j), and use singletons to finish each pattern. For r>2 the singleton stock is 1/2−1/[r(r−1)]. The singleton demand is
```
D_r= Σ_(j=2)^(floor(r/2)) (r mod j)/floor(r/j) · [v_j − (if 2j<r then v_(r−j) else 0)].
```
The r=1 and r=2 cases fill directly. For r≥3, if the stock exceeds D_r, the remaining singletons can be packed alone, so every chart is full.

## A uniform upper bound on the demand

For 2≤j≤r/5 the summand is at most 1/(r−j)≤5/(4r): ignore the complement debit, use r mod j<j, floor(r/j)≥(r−j)/j, and v_j≤1/j². The entire contribution is at most 1/4. For r/5<j≤r/2 split into q=floor(r/j)=2,3,4. The summand is at most f_q(j)=(r/q−j)/j². On [r/(q+1),r/q] this is decreasing; the sum over the integers strictly above the left edge is at most its integral plus its left-end maximum. The integral is 1/q−log(1+1/q) and the maximum is (q+1)/(q r). Thus
```
D_r ≤ 4/3 − log(5/2) + 49/(12r)
    < 13/30 + 49/(12r).
```
The last inequality follows from log(5/2)>2[(3/7)+(3/7)^3/3]>9/10. For r≥64 the last bound is below the remaining singleton stock. This uses a fixed finite cutoff, not a claim that the numerical experiment stabilizes.

For r=3,...,63 the following rational replay verifies the actual demand, with the complementary debit kept. Nothing needs to be optimized numerically.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function add([a,b],[c,d]){const n=a*d+c*b,m=b*d,g=gcd(n<0n?-n:n,m);return [n/g,m/g];}
for(let r=3;r<64;r++){
 let D=[0n,1n];
 for(let j=2;2*j<=r;j++){
   const den=BigInt(j*(j+1)), rem=BigInt(r%j),q=BigInt(Math.floor(r/j));
   D=add(D,[rem,q*den]);
   if(2*j<r)D=add(D,[-rem,q*BigInt((r-j)*(r-j+1))]);
 }
 const [u,v]=add([1n,2n],[-1n,BigInt(r*(r-1))]);
 if(D[0]*v>u*D[1])throw Error(r);
}
```

The complement pairing is the decisive repair: it removes the large packets before asking the singleton budget to fill the gaps of same-size groups. The upper bound now matches the sum-of-volumes lower bound for every fixed capacity. It does not replace the chart's integral Frobenius data.
