# The first two merger clocks after a long odd run

This sharpens the [expanding adjacent reversal](https://github.com/eliottcassidy2000/math/blob/e66656ee02d4c73865227aa789bd0a3a41f9bb2a/research/littlewood-collatz-growing-adjacent-first-merge-before-descent.md). The reversal is one family of pre-drop joins; the same long initial ascent actually gives a much simpler covering rule for **half** of its parity lifts.

Write the adjacent starts as n=2^m u−2 and n+1 with u odd. After m shortcuts the two values are X−1,3X−1 where X=3^(m−1)u. The pair cannot have merged earlier because those two values are different. From there:

* If X≡3 mod 4, both values halve first. The lower is then odd and the higher even, so the next shortcuts coincide at (3X−1)/4. The first equal-time merge has total length **m+2**. The odd original seed stays strictly above itself up to and including that meeting for m≥4, since its minimum multiplier after the ascent is (3/2)^m/4>1. This covers **one half** of the odd u classes exactly.
* If X≡1 mod 4, **no positive X merges within seven further shortcuts**, not even an isolated integer lift with unequal slopes. At the eighth there is exactly one residue class, **X≡185 mod 256**. The words on the two rays are `00011100` and `01000001` and their common value is (27X+125)/256. The original odd seed stays above itself through this join when m≥10: the least suffix multiplier along its ray is 3/128, and (3/2)^10·3/128>1. This adds **one class out of the 128 odd classes modulo 256**. Thus at least 65/128 of the odd classes in this initial-odd-run family have a specific adjacent smaller-source join by m+8, before the odd seed drops. This is an exact count for **equal-time** meetings with this particular adjacent seed and horizon, not an upper bound for joins with other seeds or different clocks.

The test of the second branch is finite and exact. For each residue x₀ mod 2^k, the two values at time k are affine functions of t in X=x₀+2^k t. Evaluate the difference at t=0 and 1. If both values are zero, the whole class merges; otherwise its integer root, if any, is explicit. The replay below eliminates all isolated t≥0, not merely tests two sample lifts. For k=1, the X≡3 case is not yet merged because one halving leaves a positive difference X.

This family includes arbitrarily long strings of odd steps. It does not classify the `111`-free survivors, and the seed n+1≡−1 mod 8 for m≥3 is not an ordinary square. These constraints matter when transferring the method to the marked square-clock problem.

```js
console.log((()=>{
function f(x,k){for(let j=0;j<k;j++)x=x&1?(3*x+1)/2:x/2;return x;}
const rows=[];
for(let k=1;k<=8;k++){
 const M=1<<k,hit=[],isolated=[];
 for(let x0=1;x0<M;x0+=4){
  const d=f(x0-1,k)-f(3*x0-1,k),d1=f(x0+M-1,k)-f(3*(x0+M)-1,k),s=d1-d;
  if(!s&&!d)hit.push(x0);
  if(s&&-d%s===0&&-d/s>=0)isolated.push(x0-M*d/s);
 }
 rows.push({k,hit,isolated:isolated.sort((a,b)=>a-b)});
}
if(rows.slice(0,7).some(z=>z.hit.length||z.isolated.length)||rows[7].isolated.length||JSON.stringify(rows[7].hit)!=='[[185,"00011100","01000001"]]')throw rows;
return rows;
})());
```
