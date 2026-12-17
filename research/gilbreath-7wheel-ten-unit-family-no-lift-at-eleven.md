# The ten-unit 7-wheel family does not lift to 11, and the obstruction is early

The [64 indefinitely extendable marked prefixes](https://github.com/eliottcassidy2000/math/blob/ab1a7c909d162f9859f97463f9fefbe453c9a156/research/gilbreath-cap-five-ten-unit-return-exact-entropy-and-live-states.md) sit among 112 legal length-100 prefixes on 7#. A single extra prime 11 excludes **every one of the 112 by its first 19 gaps**: the cumulative offsets already hit all 11 residue classes. At 18 gaps at least one still avoids a class. No periodicity of the future suffix is used. Each of 13,17,19,23,29,31,37, taken separately, also excludes all 112 by length 100.

This is stronger than failing to lift the displayed periodic tape but does not cover other edge histories on the enlarged wheel. A separate complete search, starting fresh rather than forcing those 112 histories, gives:

| Extra cutting prime | Longest budget-10 prefix | Longest prefix with a drop and return |
|---:|---:|---:|
|11|30|25|
|13|61|61|
|17|58|58|
|19|61|61|
|23|62|62|

On the 11-wheel there are exactly 24 length-30 marked prefixes. For instance start 998 and gap word `512343212345454323435343332313` attain 30. There is no length-31 prefix at budget ten. A longer tape would inherit a forbidden length-31 prefix because each loss is nonnegative. These are finite wheel restrictions under the cap-five and deficit-ten assumptions, not claims that actual prime gaps obey those assumptions indefinitely.

Replay: use the linked source's function `run(P,B)`. It already tests the extra prime when P is divisible by it.

```js
const F=run(105,10).frontier;
function admits(w,p,l){
 let x=0,s=1n;for(const c of w.slice(0,l)){x=(x+Number(c))%p;s|=1n<<BigInt(x);}
 return s!==((1n<<BigInt(p))-1n);
}
if(F.length!==112||F.some(([x,n,w])=>admits(w,11,19))||
 !F.some(([x,n,w])=>admits(w,11,18)))throw Error("boundary");
for(const p of [11,13,17,19,23,29,31,37])if(F.some(([x,n,w])=>admits(w,p,100)))throw Error("lift");
const A=[11,13,17,19,23].map(p=>{const {n,ret}=run(105*p,10).out[10];return [n,ret];});
if(String(A)!=="30,25,61,61,58,58,61,61,62,62")throw Error("sharp cutoff");
```

For the terminal count, add `let terminal=0;` alongside frontier in `run`, increment it in `record` whenever `n===30`, and return it. It is 24 for `run(1155,10)`.
