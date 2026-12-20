# Exactly a quarter of the five-wheel tapes need the last row

The [five-test optimum](https://github.com/eliottcassidy2000/math/blob/86f7bcc1ce68b6477cbfc89f81552ef1fb1811dd/research/gilbreath-million-prefix-sharp-row146-five-primes-optimal.md) for the 1,048,576-gap tape is sharp in the worst case. For the panel {3,5,13,43,193} it is also possible to measure the entire last obstruction: under uniform counting of compatible linked tapes, **exactly one quarter first become fully binary at row 146**. Not a distribution of prime gaps.

Run the [shared-variable exact row verifier](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md) on this five-test panel and the million-gap fixture; at depth 144 only index 733576 can be nonbinary, at depth 145 only index 733575 can be nonbinary, and at 146 none can. Each of the first two bad events has exact relative mass 1/4. A binary row remains binary; hence the row-145 bad event is a subset of the row-144 bad event. Their finite counts are equal, so they are the same event. The other three quarters are already binary by 144. This calculation concerns the chart with 43, not its alternate with 131.

Uniform counting on linked tapes is the product of uniform block choices: concatenate any block paths at the forced positions, with no multiplicity. To count a hot leaf, take terminal probabilities 1 for height >1 and 0 otherwise, and average each node over the options at that node. A variable skipped by reduction has total mass 1 and does not need any factor. This is a joint calculation on one shared tape, not an assumption of independence between row cells.

## Replay patch

In the linked row verifier, add `let hot=[];` before its final depth loop and insert the following immediately before the binary break:
```js
if(t>=144){
 const cache=new Map(),list=[];
 function gcd(a,b){return b?gcd(b,a%b):a;}
 function bad(x){
  if(x<256)return [BigInt(x>1),1n];
  if(cache.has(x))return cache.get(x);
  let a=0n,b=1n;
  const c=nodes[x][1];
  for(const z of c){
   const [n,d]=bad(z);a=a*d+b*n;b*=d;
   const g=gcd(a,b);a/=g;b/=g;
  }
  b*=BigInt(c.length);
  const g=gcd(a,b),v=[a/g,b/g];cache.set(x,v);return v;
 }
 for(let j=0;j<N-t;j++){
  const [n,d]=bad(a[j]);if(n)list.push([j,String(n)+"/"+String(d)]);
 }
 hot.push([t,list]);
}
```
Return `hot` alongside the other outputs, remove the optional progress notifications, and call `addWheel([3,5,13,43,193],1048576,146)`. The exact integer-fraction replay produced `[[144,[[733576,"1/4"]]],[145,[[733575,"1/4"]]],[146,[]]]`. This does not require knowing the actual half-gap selections.
