# With prime parity supplied, the exact 248-gap marked heights need modulus 43

The [sharp even-modulus threshold](https://github.com/eliottcassidy2000/math/blob/007b1ddbd425230cdaf904e63aedc06374405659/research/fermat-gilbreath-248-least-even-residue-modulus.md) is 56. If the observer may instead specify an odd positive modulus and separately use the fact that every candidate prime label is odd, the **least modulus is 43**. This gives the exact seven marked heights and in fact uniquely reconstructs the entire 303-label source.

An ordered residue word modulo odd m, together with odd labels, is equivalent to the ordered residue word modulo 2m. For m=43, the two segments separated by the fixed 248 gap have exactly one lift each under the same four exact anchors and mod-three exclusion. The fixed gap then joins the source uniquely. This is stronger than the depth-54 coalescence of the 96 mod-56 lifts, but relies on parity being supplied separately.

For even m<43 the previous lower-bound witnesses apply. For odd m≤27 the witnesses at even 2m apply; for m=29,31,33,35,37,39,41 the following additional witnesses change one of the seven target heights. Each is one signed shift of a contiguous interval, with the same anchors and all labels odd and nonzero mod 3:
```
[m, first shifted source, last shifted source, shift, changed output, its new value]
[29,-138,-138,-58,16,2]
[31,-54,-53,62,16,26]
[33,-138,-138,-66,16,2]
[35,-138,-138,-70,16,2]
[37,32,32,74,40,14]
[39,-138,-138,-78,16,2]
[41,-138,-138,-82,16,2]
```
The witnesses may be substituted into the [same fold replay](https://github.com/eliottcassidy2000/math/blob/007b1ddbd425230cdaf904e63aedc06374405659/research/fermat-gilbreath-248-least-even-residue-modulus.md) after replacing its range/count assertion. For the upper bound, use this exact suffix-count recurrence on the actual two source segments in that replay:
```js
function count(T,m){
 const r=[T[0]],n=T.length-1;
 for(let i=1;i<=n;i++) r.push(r[i-1]+1+(T[i]-T[i-1]-1)%m);
 const K=(T[n]-r[n])/m;
 let z=Array(K+1).fill(0n);z[K]=1n;
 for(let i=n-1;i>=0;i--){
  let cum=0n;
  for(let k=K;k>=0;k--){
   cum+=z[k];
   z[k]=(r[i]+m*k)%3!==0?cum:0n;
  }
 }
 return z[0];
}
if(count(A.slice(0,182),86)!==1n||count(A.slice(182),86)!==1n)throw Error("not unique");
```
This compares numerical moduli in a specified information model, not bit counts for unlabelled residue streams, and it does not claim mod 43 works for other prime windows.
