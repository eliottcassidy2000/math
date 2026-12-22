# Exact geometric exclusion radius for the q=83349 clock

For C the all-6/7 decimal Cantor set, the exact minimum ordinary (and circular) distance from any reduced u/83349 to C is
    739 / 8334900000 = 8.866333129... × 10^−8.
It is attained only by u=56492 and 63901, which are exchanged by x↦13/9−x. The nearest endpoints are the lower endpoint of the prefix 6777766 and the upper endpoint of the prefix 7666677. This is a fixed-denominator exact result, complementary to [the shallow cubic clock](https://github.com/eliottcassidy2000/math/commit/fda2d2f4fa7e01ecd1e9993734a449c0658eb31b), not a stronger uniform formula in q.

To certify distance, for a length-L integer prefix P with digits 6/7 consider the closed interval [(P+2/3)/10^L,(P+7/9)/10^L]. Both endpoints really lie in C. The union contains C, and any point outside the union has exactly the same distance to C as to the union. At L=7 all 47,628 reduced fractions are outside. Binary search the nearest interval on either side and compare on a common integer denominator; use the wrap interval at either end if measuring circular distance. Thus the finite computation verifies the exact infinite-set distance, not a truncated approximation.

```js
const q=83349,T=9*10**7,Q=T*q;let A=[0];for(let j=0;j<7;j++)A=A.flatMap(p=>[10*p+6,10*p+7]);const lo=A.map(p=>(9*p+6)*q),hi=A.map(p=>(9*p+7)*q);let n=0,min=Q,who=[];
for(let u=1;u<q;u++){if(u%3===0||u%7===0)continue;n++;let w=T*u,l=0,h=128;while(l<h){let j=(l+h)>>1;if(hi[j]<w)l=j+1;else h=j}if(l<128&&lo[l]<=w)throw Error("clean prefix");
let d=Math.min(l<128?lo[l]-w:lo[0]+Q-w,l?w-hi[l-1]:w+Q-hi[127]);if(d<min){min=d;who=[]}if(d===min)who.push(u);}
if(n!==47628||min!==665100||who.join()!=="56492,63901")throw Error("distance");
```

Another way to find the depth adaptively is to refine only intervals that still contain some reduced u/q. Leaving a parent interval is not by itself enough to discard it for computing the global minimum, but it becomes terminal if neither of its two children contains a candidate: distances within the removed middle gap are exact because its endpoints are in C. This corresponds to stopping at the first witnessed outside digit, rather than clipping an entire high-order stencil. It can be useful when a pi approximation comes with an actual numerator. No such late pi approximation was constructed here.

Archive: [Collatz physical first hit](https://github.com/eliottcassidy2000/math/commit/ae76c0a53e21730173c5a661e55022b8e3222630), [Pell exact mantissa phases](https://github.com/eliottcassidy2000/math/commit/bdbffd8cc6bc139cfe0bb06be6623e5887e13463), and [paired prefix/suffix selection](https://github.com/eliottcassidy2000/math/commit/35322a5ac4ebd65cc82a2212da173a7f29d7dc28).
