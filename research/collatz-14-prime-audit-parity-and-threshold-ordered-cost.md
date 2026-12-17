# One running parity bit saves 162 tests on the same 14-prime bank

For the [336-suffix ordered audit](https://github.com/eliottcassidy2000/math/blob/3ebbf36459c92d7fb8da0797166d146e227232a2/research/collatz-width83-dyadic-only-72-70-sharp-fixed-prime-banks.md) keep the very same shared 14-prime bank, and let one already-computed label choose the test order. **Final odd count mod 2** gives 917 tests instead of 1079: 589 over 230 odd-count suffixes and 328 over 106 even-count suffixes. The two optimal orders conditional on the actual branch label cost 517 and 515 on that same bank. Thus the one-bit parity label beats the branch-label partition by 115 tests, without changing a prime or a sieve verdict.

There is a stronger one-bit threshold if the odd count is already available: **53 versus at least 54** gives 848 tests, split 405 and 443. Among single thresholds on the final count this is optimal. Retaining the exact count gives 804 tests, split 405,294,86,18,1 for the five counts 53 through 57. These are exact optima for the stated partitions and fixed bank; no global optimality across arbitrary labels or larger prime banks is claimed. The existing carry calculation already retains the count, so these labels need not disclose any Pell exponent or add a prime read.

Replay: use `census`, `order`, and `rowSets` from the linked note. Then append:
```js
const B=[7,29,31,127,769,2017,2377,2521,3583,4801,5119,51199,52609,131071];
function by(f){
 const groups=new Map;
 for(const [i,r] of census.R.entries()){
  const k=f(r);if(!groups.has(k))groups.set(k,[]);groups.get(k).push(i);
 }
 return [...groups].sort(([a],[b])=>a-b)
   .map(([k,I])=>[k,I.length,order(I,rowSets,B)[0]]);
}
const h=[53,54,55,56].map(t=>by(r=>+(r[2]>t)).map(x=>x[2]));
if(String(by(r=>r[0]))!=="0,166,517,1,170,515"||
 String(by(r=>r[2]%2))!=="0,106,328,1,230,589"||
 String(h)!=="405,443,902,125,1047,19,1076,1"||
 String(by(r=>r[2]).map(x=>x[2]))!=="405,294,86,18,1")throw Error("side information");
```
