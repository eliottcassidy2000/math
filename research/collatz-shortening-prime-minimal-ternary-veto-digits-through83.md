# Two ternary digits are enough, and often necessary, at the first shortening prime

Use the [unshortened masks](https://github.com/eliottcassidy2000/math/blob/b054d8d579b03bc7a0d817eed4ff40470157c1d7/research/collatz-first-ternary-shortening-visible-in-square-masks.md) of the 3,406 marked repair/orbit rows through cap 83 at p=19,131,877. Keep the exact origin and all non-ternary marks, and ask how much of the ternary address is needed to recover each rejection. If the full ternary exponent mark is t=t₀ mod 3^e, its truncation through d digits, d≤e, is exactly the exponents t₀+3^d k. The anchored unshortened mask B therefore passes that truncation iff B meets the multiples of 3^d. The two raw periods, 9 and 36, both have exact ternary valuation two. Retaining d=2 already gives precisely the full marked Boolean test, and forgetting only the actual last digit never changes it here: the minimum full e on the charts is 29 and 28, respectively.

| Chart | Always pass on the marked orbit | Already fail with 0 digits | First fail with 1 digit | First fail with 2 digits |
|---|---:|---:|---:|---:|
| 5/13 | 504 | 156 | 822 | 1340 |
| 12/13 | 239 | 6 | 121 | 218 |

Of the 1,558 two-digit-essential rows, at one digit the 5/13 chart leaves exactly one passing phase on 1,014 rows and two on 326. On 12/13, quotient by the sign half-turn first; the one-digit mask then leaves respectively one, two, three, or four passing phases on 125,73,17,3 rows. This counts rejection by this prime alone and does not discard any condition at other primes.

Replay: generate the RAW list with unshortened stride as in the linked mask note; its field M is the modulus of the refined cylinder in the coordinate whose increment is already a unit on the 3-adic chart. The original exponent digit lift uses e=log₃M. Append:

```js
const exp={5:[2822,504,156,822,1340,29],12:[584,239,6,121,218,28]}, out={}, profiles={};
for(const r of R){
 let a=out[r.kind]??=[0,0,0,0,0,Infinity];
 const z=r.phases[0],B=z.B,e=BigInt(r.M).toString(3).length-1;
 if(BigInt(r.M)!==3n**BigInt(e)||z.n!==(r.kind===5?9:36))throw Error("precision");
 a[0]++;a[5]=Math.min(a[5],e);
 if(B.some(i=>i%9===0))a[1]++;
 else if(!B.length)a[2]++;
 else if(!B.some(i=>i%3===0))a[3]++;
 else {
  a[4]++;const p=profiles[r.kind]??={};
  const h=B.filter(i=>i%3===0).length/(r.kind===12?2:1);
  p[h]=(p[h]??0)+1;
 }
}
if(JSON.stringify(out)!==JSON.stringify(exp)||
 JSON.stringify(profiles)!=='{"5":{"1":1014,"2":326},"12":{"1":125,"2":73,"3":17,"4":3}}')throw Error("veto census");
```
