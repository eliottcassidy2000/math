# A Rule 30 right-boundary 128-clock lasts at least 171 columns after the defect

Extend the [sharp period-64 search](https://github.com/eliottcassidy2000/math/blob/1139634f395f9f09f902c5a8f1a12abc2a52a1fd/research/rule30-sharp-post-defect-right-boundary-period-caps-through-64.md) by keeping its two-column state and computing cyclic integration via repeated shift-XOR. The following 171-bit continuation, in the same starting phase, is valid at period 128 and ceases to be valid at period 64 after 85 columns. So it has **least period 128** over the whole prefix. This is a lower bound on the 128-period depth, not an exhaustive graph bound or a claim about Rule 30's fixed center.

```
001000111010100100101011100010011011000000000001111100110101111111110010101111111110001111001101011110110010100001011000000000001011100100100010111101110010011010011000000
```

For the update c(t+1) xor c(t)=f(t), the inclusive prefix-XOR word is f times (1+S)(1+S²)…(1+S^(P/2)) with truncation, when P is a power of two. Its final bit is the parity guard; shifting once supplies the continuation with initial bit zero. Complementing supplies the other continuation. Replay:

```js
const witness="001000111010100100101011100010011011000000000001111100110101111111110010101111111110001111001101011110110010100001011000000000001011100100100010111101110010011010011000000";
function survived(P) {
 const n=BigInt(P),mask=(1n<<n)-1n;
 let a=mask/3n,b=a,j=0;
 for(const bit of witness) {
  let f=a|b;
  for(let s=1n;s<n;s*=2n) f^=f<<s;
  f&=mask;
  if(f>>(n-1n))break;
  const c=((f<<1n)&mask)^(bit==='1'?mask:0n);
  a=b;b=c;j++;
 }
 return j;
}
if(survived(64)!==85||survived(128)!==171)throw Error('witness');
```

This witness was found by depth-first continuations near the earlier 64-period witness rather than by completing the exponentially larger 128 state graph. The shorter period check is enough: a temporal sequence returning after 128 has least period dividing 128, and all proper divisors divide 64.
