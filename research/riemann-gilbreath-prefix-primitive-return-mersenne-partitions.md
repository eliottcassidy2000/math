# The support edge of the prefix return law is a Mersenne partition problem

The synthetic [subtract-one/double automaton](https://github.com/eliottcassidy2000/math/blob/46b3f0aa2af5d540ebc4ce051109910d4e96db11/research/gilbreath-prefix-first-hit-lacunary-series.md) takes 0 as subtraction and 1 as doubling; hitting 0 ends the path. The recent [local CLT](https://github.com/eliottcassidy2000/math/blob/17512db229a8dbb43eb11d8e018cfb6c289d2668/research/gilbreath-bayes-deficit-conditioned-bit-count-local-clt.md) describes the center of the word counts. At the long-word edge for a fixed number of doublings, the exact counts are instead partitions into 1,3,7,15,31,... until the first return barrier cuts them off.

A primitive return goes from height 1 back to 1 without visiting 1 in the interior. For k≥2 doublings it realizes every length
```
3k−1 ≤ length ≤ 2^k+k−1.
```
For k=1 the unique word is 10. Write D for the deficit below the maximum length. **For 0≤D<2^(k−1)−1 the exact count of primitive returns is the number of partitions of D into Mersenne parts.** At equality exactly two of those partitions must be discarded for k≥3 (one for k=2).

## Deficit dictionary

Let h_i be the height before doubling i and z_i the number of subtractions before doubling i+1. Then h₁=1 and h_(i+1)=2h_i−z_i. Primitivity is precisely h_(i+1)≥2 for all i<k; the terminal subtraction run is forced. The total number of subtractions is the sum of the heights h_i, since doubling at h adds h and a return has net displacement zero. Thus
```
D = Σ_(i<k) (2^(k−i)−1) z_i .
```
This is an exact injection into partitions: each part records *where* a subtraction occurred before the final descent, not just how many zeros the whole word has.

A premature return or death at or before doubling i+1 requires Σ_(j≤i) 2^(i−j)z_j ≥ 2^i−1. Each unit of this lost height costs at least (2^(k−i)−1) in D, with strict inequality for j<i; hence the first possible violation at i costs exactly (2^i−1)(2^(k−i)−1). The minimum over i is 2^(k−1)−1, attained just at i=1 and i=k−1 (one index when k=2). The violating partitions at the threshold are therefore the single largest part and the all-ones partition. For k=6, all deficits through 30 use the ordinary partition rule; the first failures occur at 31, where exactly two are deleted.

## No holes in the length range

Starting at a forced doubling from an integer h≥2 with s doublings remaining, the possible sums of the doubling heights fill [h+2(s−1),(2^s−1)h]. For s=1 this is immediate. For s≥2 the next doubling height ranges over all t=2,...,2h. By induction the corresponding intervals [h+t+2(s−2),h+(2^(s−1)−1)t] overlap or abut; their endpoints yield the claimed interval. After the first doubling from 1, the second must begin at 2, giving the stated support. Both endpoints have unique words.

This is the support of a *single primitive return*, not of an arbitrary concatenation of returns or of a prime-gap row. The Mersenne weights arise by propagating the lost unit through each remaining doubling, an exact analogue of preserving the carry in a first-crossing calculation.

## The next band also has an exact count

Put M=2^(k−1)−1, S=3(2^(k−2)−1), k≥4, and let P be the unrestricted Mersenne partition count. For 0≤a<S−M,
```
number of primitive returns at deficit M+a = P(M+a) − P(a) − Σ_(s=0)^a P(s).
```
At a=S−M subtract two further (one when k=4).

Until S only the first or last intermediate barrier can be breached. The first has z₁≥1 and contributes P(a). For the last, write B=Σ z_i. Its breach is (D+B)/2≥M because 2^(k−1−i)=(2^(k−i)−1+1)/2. Equivalently the sum of the halved Mersenne weights, discarding the zero weight on the unit part, is at most a. For each such partition of s≤a, the original nonunit parts have total ≤3s≤D, so the number of original unit parts is uniquely determined. This gives the sum of P(s). The first and last exclusions are disjoint here: using one largest coin and still failing the last barrier costs at least M+(2^(k−2)−1)=S+1. The next barrier minimum S occurs just at i=2 and i=k−2, and equality uses only z_i=2^i−1. These words breach neither endpoint barrier.

## Replay

Exact integer comparisons through eight doublings. The dynamic count uses the height constraint; the partition count is a separate unrestricted coin recurrence.

```js

let checks=0;
const hmax=8;
function parts(D){const a=Array(D+1).fill(0n);a[0]=1n;for(let m=1;(2**m-1)<=D;m++){let j=2**m-1;for(let r=j;r<=D;r++)a[r]+=a[r-j]}return a}
function counts(k){
 let dp=new Map([[1,1n]]), B=1<<k, out=Array(B).fill(0n);
 for(let i=1;i<k;i++){
   const q=new Map(),w=(1<<(k-i))-1;
   for(let [key,v] of dp){let h=key%B,D=(key-h)/B;
    for(let j=0;j<=2*h-2;j++){let z=(D+w*j)*B+2*h-j;q.set(z,(q.get(z)||0n)+v)}
   } dp=q;
 }
 for(let [key,v] of dp)out[Math.floor(key/B)]+=v;
 return out;
}
for(let k=2;k<=hmax;k++){
 const cap=(1<<(k-1))-1, bound=(1<<k)-2*k;
 const C=counts(k), s=3*((1<<(k-2))-1), P=parts(Math.max(cap,s));
 for(let i=0;i<C.length;i++){if((C[i]>0n)!==(i<=bound))throw [k,i,"support"];checks++}
 for(let i=0;i<cap;i++){if(P[i]!==C[i])throw [k,i,"partitions"];checks++}
 if(P[cap]-C[cap]!==BigInt(k===2?1:2))throw [k,"threshold"];
 if(k>=4){let sum=0n;for(let a=0;a<=s-cap;a++){sum+=P[a];if(C[cap+a]!==P[cap+a]-P[a]-sum-BigInt(a===s-cap?(k===4?1:2):0))throw [k,a,"second band"];checks++}}

}
console.log(checks);

```
