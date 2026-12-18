# Five deadlines already reward interleaved labels

The [arbitrary-label continuum theorem](https://github.com/eliottcassidy2000/math/blob/2914ce6e469f8cb014d717fa83a61c5303e5ea77/research/gilbreath-deadline-arbitrary-labels-closed-set-capacity.md) proves that contiguous, equal-width log labels attain the dense minimax benchmark. **It does not extend to arbitrary finite banks.** With two labels the first counterexample is at five available masses.

Take masses proportional to (1,4,32,64,1024), i.e. base-two log coordinates 0,2,5,6,10. The uniquely optimal partition, up to renaming labels, is
```
{0,10} | {2,5,6}.
```
Its worst-prior exponentiated loss minus 1 lies in [0.992277,0.992278]. The best contiguous split is {0,2}|{5,6,10}, in [1.029285,1.029287]. Monotonicity of log makes this a strict gap for the actual loss in nats as well. Both comparisons are exact rational interval certificates.

For any partition, its worst-prior loss is the maximum within-label capacity by [the chain-rule reduction](https://github.com/eliottcassidy2000/math/blob/9f14828c8d9c7a12fed66799c533db8b00f15ff9/research/gilbreath-deadline-fixed-prior-compression-exact-minimax.md). The within-label exponentiated capacity minus one is the sum of consecutive positive edge weights in that label. At gaps n log 2 the edge has value (2^n−1)·2^(−n·2^n/(2^n−1)). The replay compares the endpoint costs by raising rationals to the integer power 2^n−1; it does not rely on floating-point logs or roots.

## Why five is the least possible size for two labels

With at most three masses, a two-element label is cheapest when its points are adjacent. With four masses, if the label sizes are 2 and 2, the adjacent pairing is no worse than any other: both crossing pairs are individually longer than the adjacent pairs, while nesting gives a pair spanning the full span. If label sizes are 1 and 3, an interior singleton leaves the other label with a long gap. Move the singleton to the farther endpoint of that long gap, replacing that triple by three consecutive points: its other gap is unchanged and the long gap shrinks. Thus a contiguous optimum always exists up to four points.

The compression difference is discrete rather than a contradiction of the continuum formula: the two endpoints can share one nearly saturated edge on this bank, while filling the middle interval would add many small positive edges. This classifies a finite logging counterexample, not a prime-gap distribution.

## Exact replay

```js
const scale=1000000n;
function edge(n){
 const B=2n**BigInt(n), D=B-1n, P=BigInt(n)*B;
 let lo=0n,hi=scale;
 const right=(scale*D)**D;
 while(hi-lo>1n){
  const mid=(lo+hi)/2n;
  if((mid**D)<<P <= right)lo=mid;else hi=mid;
 }
 return [Number(lo),Number(hi)];
}
const X=[0,2,5,6,10];
function box(A){
 const ans=[0,0];
 for(let i=1;i<A.length;i++){const v=edge(A[i]-A[i-1]);ans[0]+=v[0];ans[1]+=v[1];}
 return ans;
}
function cost(A,B){const a=box(A),b=box(B);return [Math.max(a[0],b[0]),Math.max(a[1],b[1])];}
const unrestricted=cost([0,10],[2,5,6]);
const intervals=X.slice(1).map((_,j)=>cost(X.slice(0,j+1),X.slice(j+1)));
if(unrestricted[1]>=Math.min(...intervals.map(x=>x[0])))throw Error([unrestricted,intervals]);

const T=[];
for(let m=1;m<16;m++){
 const A=X.filter((_,j)=>j===0||!(m>>(j-1)&1)),B=X.filter((_,j)=>j>0&&(m>>(j-1)&1));
 T.push([m,cost(A,B)]);
}
if(T.some(([m,[lo]])=>m!==7&&lo<=unrestricted[1]))throw Error(T);
if(intervals.some(([lo],j)=>j!==1&&lo<=intervals[1][1]))throw Error(intervals);

```
