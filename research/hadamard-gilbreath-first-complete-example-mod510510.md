# One full actual-prime cube modulo 510510

Refine the [14389 mod 30030 example](https://github.com/eliottcassidy2000/math/blob/2117e46993aaa0318d2c15e7977aeae97cca2ee2/research/hadamard-gilbreath-two-full-consecutive-prime-cubes-mod30030.md) to **104479 mod 510510**, fixing the starting prime's phase at every prime through 17. Keeping three old windows, a progression sieve found the five missing masks. All eight intervals of length 102 were then trial divided independently.

|Mask|Start|
|---:|---:|
|0|192201503869|
|1|10686939867979|
|2|881133217339|
|3|1063402134169|
|4|97648415239|
|5|415764553579|
|6|474515575909|
|7|14376323656069|

The three adjacent swapped gap pairs are (12,18) or (18,12), followed by a final 12. Even and odd mask banks have identical pairwise joint histograms on arbitrary named gaps, but depth-six apices 0 and 6. This remains a bulk obstruction, not a counterexample at prime 2. We do not assert that this is the earliest complete phase.

```js
const starts=[192201503869,10686939867979,881133217339,1063402134169,97648415239,415764553579,474515575909,14376323656069];
function isPrime(n){if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
for(const [w,n] of starts.entries()){
 const want=[0,...[0,1,2].flatMap(j=>[30*j+((w>>j&1)?18:12),30*(j+1)]),102];
 const have=Array.from({length:103},(_,j)=>j).filter(j=>isPrime(n+j));
 if(n%510510!==104479||String(want)!==String(have))throw Error([w,n,want,have]);
 let R=have.slice(1).map((q,i)=>q-have[i]);
 while(R.length>1)R=R.slice(1).map((q,i)=>Math.abs(q-R[i]));
 if(R[0]!==6*(w.toString(2).replaceAll("0","").length%2))throw Error([w,n,R]);
}
```