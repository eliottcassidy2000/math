# The landing 12/13 square pair needs exactly one 111, with a full dyadic register afterward

On the marked branch 12, require square chords at both landings 12 and 13 and both ordinary smaller fresh rivals. The no-`111` corridor is impossible from step 17 on. **Allow exactly one occurrence of `111` and the sharp reverse cap is again 75:** all four of the [length-(75,70) cylinders](https://github.com/eliottcassidy2000/math/blob/cb75fd6129125fd9418103850b068fa55dcddf28/research/collatz-landing13-first-genuine-double-square-shared-joins-71-75.md) have infinitely many actual square-chord seeds that do not drop for 64 steps, with just that one occurrence. In fact 64 can be replaced by any finite depth at least 17. The rivals are not required to be squares.

## Why the triple is forced

Following the [joint conic dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/ad3f0c55ae9628cbc030bdc17924158ca929024a/abstract-concepts/landing-cylinder-overlap-and-joint-square-conic.md), put the two chords on the same seed. Write x=7163+8192t, the branch's dyadic address. The chord roots satisfy
`alpha²=18640+21314t` and `beta²=24379+27875t`.
Modulo 32 the first gives 16+2t, so t=0,8,10 mod 16. The second gives 11+3t mod 16; only t=10 survives. This gives x=89083 mod 2^17. Its parity prefix is `11011011010110111`; the sole triple ends at step 17. This joint local obstruction independently recovers the strict-corridor veto in the [parallel audit](https://github.com/eliottcassidy2000/math/blob/881cf35401ac01c727a56b66ac2c2b1c644f88c5/research/collatz-depth64-all-9365-pin12-words-and-sharp-71-double-square-joins.md).

## Why nothing else is forced at 2

Use the known positive marked 12/13 ray from the [global norm classification](https://github.com/eliottcassidy2000/abstract-structures/blob/283a3bff00966899814991b87300f22fbb654689/research/collatz-first-thirteen-global-double-square-chord-pair-classification.md), with D=23765110, X=27875 alpha, Y=5 beta. Throughout the specified address, v2(X)=1 and Y is odd. For the fundamental positive norm-one unit U, the 1008-term continued fraction gives U²=(7089,162452) mod 2^20 in scalar/imaginary coordinates. For (U²)^h=(a_h,b_h), h nonzero, squaring and then taking odd powers give v2(b_h)=2+v2(h) and v2(a_h−1)=2v2(b_h). Indeed a_h≡1 mod 4, v2(D)=1, and (a_h−1)(a_h+1)=D b_h². The imaginary coefficient doubles in valuation one digit at a time, since b(2h)=2a_h b_h; odd powers preserve the leading digit by binomial expansion.

In X'=a_h X+D b_h Y, the second difference term has valuation 1+v2(b_h), strictly lower than the first. Thus v2(X'−X)=1+v2(b_h), and v2(X'+X)=2. The seed formula x=(4096 X²/27875²−13349)/10657 gives
`v2(x'−x)=17+v2(h)`.
To maintain all odd divisibilities of the actual marked ray, including any fixed ternary cylinder, choose a stride (U²)^R with R **odd**: the odd primes in the verification modulus are 3,5,223,10657, each either ramified (norm-one order 2p mod p) or, at 3, split (order 2 mod 3). The unit U² has odd order in each residue group, and higher prime powers add only odd factors. The retained dyadic marks also persist: Y stays odd, denominators 27875 and 5 are odd, and x stays in the prescribed 17-bit class. Start at a positive witness for each cylinder provided by the [exact ternary register](https://github.com/eliottcassidy2000/math/blob/4ef9aff4d40a20f854f57912223495b5f86aa96d/research/collatz-branch12-double-square-chords-exact-ternary-register.md). Its seed differences along the new stride then have valuation exactly 17 plus the valuation of the difference of the stride indices. At precision 2^(17+k), the first 2^k indices therefore give every extension exactly once. Taking arbitrarily large indices in an index class preserves it and retains the two smaller rivals.

## One triple suffices

After the forced 17 bits, append `011` repeatedly and truncate at any desired depth. Each such three-step block multiplies the affine slope by 9/8. The smallest slope of its partial blocks occurs at the first, even, step, and the slope at step 17 is 3^12/2^17, so the subsequent first halving stays above 1. Direct prefix check gives slope strictly above 1 at every nonzero step through 17. The affine offsets are nonnegative, so there is no descent at any step of the prescribed finite word. At depth 64 the address is 5420404349318945787 mod 2^64, and it can be used in all four cylinders. The older through-74 exclusion holds before the additional corridor restriction, so the one-triple cutoff is sharp. These are different finite-horizon seed families, not a single integer with infinite nondescending orbit.

### Small exact replay

```js
const sq=m=>new Set(Array.from({length:m},(_,i)=>i*i%m));
const ts=Array.from({length:16},(_,t)=>t).filter(t=>sq(32).has((18640+21314*t)%32)&&sq(16).has((24379+27875*t)%16));
if(String(ts)!=="10")throw Error("dyadic obstruction");
const w="11011011010110111"+"011".repeat(15)+"01";
let x=0n,A=1n,B=0n,Q=1n, triples=[];
for(let j=0;j<w.length;j++){
 const b=BigInt(w[j]); if((A*x+B)/Q%2n!==b)x+=Q;
 if(b){A*=3n;B=3n*B+Q}
 Q*=2n;
 if(A<=Q)throw Error("descent slope");
 if(w.slice(j-2,j+1)==="111")triples.push(j+1);
}
if(w.length!==64||x!==5420404349318945787n||x%131072n!==89083n||String(triples)!=="17")throw Error("address");
```
