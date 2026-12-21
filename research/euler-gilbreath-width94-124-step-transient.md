# A 124-step transient to zero at width 94 and cap 46

The [110-step lower bound](shannon-gilbreath-width94-nonclock-110-step-transient.md) can be raised to **124** using the same reverse overlap rule. Starting at zero, put T=2^93 and execute x↦((x XOR (x≫1)) AND (T−1)) OR (bT) with the following reverse bits:
```
1111111111111100111100111111101001101101000101100001110111010110000110101010000000000000000000000000000000000000000000000000
```
Every intermediate x is nonzero and distinct, and its Hamming weight is at most 46 (the maximum is exactly 46). The endpoint is 706452013655968357809487. Since 94>2·46 the forward bounded-weight successor is unique: two solutions of the overlap equations differ by the all-ones word and cannot both meet the cap. Thus the endpoint takes exactly 124 steps to reach zero, not a nonzero periodic clock. Projecting to width 93 still gives a bounded successor path ending at zero; uniqueness persists at that width as 93>92. No claim of maximality or of realizability by prime half-gap data is made.

Independent replay:
```js
const word="1111111111111100111100111111101001101101000101100001110111010110000110101010000000000000000000000000000000000000000000000000";
let x=0n, M=(1n<<93n)-1n, seen=new Set(), best=0;
for(const b of word){
  x=((x^(x>>1n))&M)|(BigInt(b)<<93n);
  let w=0; for(let v=x;v;v&=v-1n) ++w;
  if(!x||seen.has(x)||w>46) throw Error("bad state");
  seen.add(x); best=Math.max(best,w);
}
if(seen.size!==124||best!==46||x!==706452013655968357809487n) throw Error("bad certificate");
```
The word was found by bounded beam search with randomized tie-breaking, but it is certified by exact integer replay, independently of search coverage. This tightens a transient bound in the actual overlap model; it does not establish sparse-driver recurrence on prime data.
