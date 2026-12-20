# Exact reading costs for the optimal-fence parity mask

The [seven-bit parity law](https://github.com/eliottcassidy2000/math/blob/497a563c8ed842922038c1dd26046ac8a3cfab60/research/gauss-gilbreath-optimal-fence-parity-fourier-law.md) has 128 possible masks, so its worst-case exact reading cost is seven bits. Its optimal mean cost depends on whether a read is allowed to combine several bits.

Let x and y be the corrected 37- and 47-bits and z the independent weight-ten flag. Put b=73758720. The other four bits are fair and independent. An optimal prefix code for arbitrary yes/no reads has mean length **6.75 − 1/(6b) = 2987228159/442552320**. It can keep the four fair bits literally. For the remaining triple, assign length 2 to (z,x,y)=(1,0,1); assign length 4 to (0,1,0) and (0,1,1); assign length 3 to the other five outcomes. The lengths have Kraft sum 1/4+2/16+5/8=1. Its largest total length is eight. At maximum depth seven, all 128 leaves necessarily have length exactly seven. The small 47-bit bias pays for the fractional improvement over 6.75.

For global average optimality over all 128 outcomes, use Huffman's algorithm on the exact masses:
```js
const b=73758720n,q=[3n*b/2n-1n,3n*b/2n+1n,b/2n-1n,b/2n+1n];
const a=[...q,...q.map(x=>2n*x)].flatMap(x=>Array(16).fill(x));
let time=0n;
while(a.length>1){
 a.sort((u,v)=>u<v?-1:u>v?1:0);
 const s=a.shift()+a.shift();time+=s;a.push(s);
}
if(time*442552320n!==2987228159n*192n*b)throw Error("Huffman");
```
The denominator 192b normalizes the 128 masses. If reads instead are restricted to **named parity coordinates of the physical primes**, every read gives an affine linear bit of the seven free coordinates. Because all 128 points of that affine space are possible, fewer than seven linear reads along any path leave at least two possible masks, even for adaptive choice of the next prime. The mean cost of exact recovery in that model remains seven. This is a finite repair-information result, not a prime occurrence claim.