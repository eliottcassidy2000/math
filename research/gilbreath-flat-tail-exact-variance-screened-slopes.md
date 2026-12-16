# The complete fringe distribution has just four possible weights

The [joint fringe count](https://github.com/eliottcassidy2000/math/blob/6cc23422cb349a2338ce77938202b327cf159114/research/gilbreath-flat-tail-fringe-joint-density-and-shift-price.md) averages over both shift and start. The higher-moment calculation tells how concentrated that average is. Use the same six head deficits (35,35,33,26,18,18), fringe prime p>265, missing tail indices d through 5, and r=6−d. Let W(u) count start residues avoiding every endpoint at a specified slope u.

For d=0,1,2,3,4,5 the number b of slopes hitting two holes is respectively 8,7,5,3,1,0; none hits three. Count ratio multiplicities exactly, reducing the rational ratios a=D_i/(i−j) with i≠j. The bound 265 on a nonzero cross determinant means no modular coincidence can change that histogram. Each hole is hit by five slopes, so the **whole** distribution, including multiplicities, is
```
W = p−5   :  1 slope (u=0)
W = r     :  p−1−5r+b slopes
W = r−1   :  5r−2b slopes
W = r−2   :  b slopes (absent when r=1).
```
Thus a uniformly chosen slope has
```
sum W   = (r+1)(p−6)+1
sum W²  = (p−5)²+(p−1)r² − 10r²+5r+2b.
```
The overlap number b disappears from the first moment but appears in the second. The raw variance is p+O(1), despite the mean tending to r+1: the single zero slope carries essentially all second-moment mass. After sampling an endpoint-compatible (slope,start) pair, the slope is size-biased by W. More strongly, with *two independent compatible starts at the same slope*, conditional probability of zero slope is (p−5)²/sum W² = 1−r²/p+O(p⁻²). For one compatible start it tends only to 1/(r+1). This distinction concerns local screen reuse, not frequency of primes.

The arithmetic of the six entries only enters through the marked collision list. For a broader fixed head, use its full ratio multiplicity histogram instead. This adds a second-moment companion to the [depth bound from the first and last holes](https://github.com/eliottcassidy2000/math/blob/a15847ee2d2c5471ba2f9299bd8c7adfe845151e/research/gilbreath-monotone-head-sharp-fringe-d-offset-bound.md); neither gives a Gilbreath wall bound.

```js
const D=[35,35,33,26,18,18], gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const B=[];
for(let d=0;d<6;d++){
 const K=new Map();
 for(let j=d;j<6;j++)for(let i=0;i<6;i++)if(i!==j){
   const h=gcd(D[i],i-j), k=[Math.sign(i-j)*D[i]/h,Math.abs(i-j)/h].join('/');
   K.set(k,(K.get(k)||0)+1);
 }
 if([...K.values()].some(n=>n>2))throw Error("triple collision");
 B.push([...K.values()].filter(n=>n===2).length);
}
if(B.join()!=="8,7,5,3,1,0")throw Error("double collisions");
```
