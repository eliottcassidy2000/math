# Three-cut erasure changes the prime weight by an exact rational factor

The two nonreversed [sharp cut-45 witnesses](https://github.com/eliottcassidy2000/math/commit/1522bd5151b2503e673068ded889bb233db75014) differ by moving just the offset 210 to 214. [Euler observed](https://github.com/eliottcassidy2000/each-problem/commit/5a347d7ff006984a76e4c61a98e922739da31a76) that the entire integer difference rows agree from cut three onward, while their small wheel selectors differ. Here is a transferable local eraser and the complete arithmetic weight of its named sharp instance.

## A six-cell switch that erases in three cuts

Let a=m-h, b=m+h, h>0. Take nonnegative integer data with a local patch

    (m,a,b,q,q,v), with q in {a,b} and |v-q|=h.

Switch a,b, leaving all other sites and the entire exterior unchanged. The first difference changes only one cell: the difference from b to q changes between 0 and 2h. Its two neighboring first differences are 2h and 0, with a further h on both relevant exterior sides. At cut two, the altered pair is (0,2h) versus (2h,0); the two immediate exterior cells of that pair both equal h. Cut three makes all three relevant differences h,2h,h in either order. The full rows agree thereafter. This proof is independent of the exterior. The cap-ten case is the patch (3,2,4,2,2,3), and h=1. On the prime-offset side this swaps adjacent raw gaps 2(a+1),2(b+1) and changes exactly their shared offset, by 4h.

## Exact difference of singular series

For a pattern A let ν_p(A) be its distinct occupied residues mod p. If A_{210}, A_{214} are the two named offsets, then

    S(A_214)/S(A_210) = product_p (p-ν_p(A_214))/(p-ν_p(A_210)).

This is the standard [prime-tuple singular series](https://annals.math.princeton.edu/wp-content/uploads/annals-v170-n2-p10-p.pdf#page=5); their cardinalities agree, and for p>292 all offsets are distinct in each chart. In fact the possible changes in the cardinality factors occur only at primes dividing a nonzero difference from 210 or 214 to a common site. A residue selector can keep exchanging actual classes at larger primes while the factor is equal.

The **only** different cardinality factors are as follows. The last two columns count admissible starting classes:

| prime | 210 chart | 214 chart |
|---|---:|---:|
| 31 | 2 | 3 |
| 37 | 5 | 4 |
| 41 | 11 | 10 |
| 47 | 14 | 13 |
| 59 | 20 | 21 |
| 71 | 29 | 30 |
| 73 | 33 | 32 |
| 79 | 38 | 37 |
| 89 | 48 | 49 |
| 97 | 54 | 53 |
| 101 | 57 | 58 |
| 107 | 63 | 64 |

The exact ratio is **11420864/10614483 = 1.075969880…**. Cutting off at 47 gives only 78/77, so it even underestimates the size of the arithmetic distinction despite seeing the full distinction *in the late integer rows*, which is zero. Reversing offsets preserves the occupied cardinalities, so the same ratio applies to the two reversal classes.

This is an unconditional comparison of the two series. Under the Hardy–Littlewood asymptotic for all fixed prime tuples it is also the asymptotic occurrence ratio for **consecutive** prime tuples of the two types: finitely many skipped odd offsets can spoil consecutiveness; for any one of them, the enlarged tuple contributes either O(1) (inadmissible) or O(X/log(X)^48), versus a leading order X/log(X)^47. The even skipped offsets are automatically composite once the starting prime is odd. Dickson alone gives occurrence but does not give the ratio.

For context, [the older invisible-bank result](https://github.com/eliottcassidy2000/math/commit/7566b064233bc777a6cba383fd45f21c469c8d77) changes the singular series by adding distant sites. Here the tapes maintain the same span, number of sites and cap, and the weight splits across a single forced local extremal switch.

### Replay

```js
const w=["4012321040434040434043434322132422321012040104","4012321040434040434043434322134222321012040104"];
const D=a=>a.slice(1).map((y,i)=>Math.abs(y-a[i]));
const offsets=w.map(s=>{const a=[0];for(const x of s)a.push(a.at(-1)+2*(+x+1));return a;});
const array=w.map(s=>D(D(D(Array.from(s,Number)))));
if(String(array[0])!==String(array[1]))throw Error("not erased");
const gcd=(a,b)=>b?gcd(b,a%b):a;
let numerator=1n,denominator=1n;
for(let p=2;p<=292;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const [a,b]=offsets.map(s=>p-new Set(s.map(x=>x%p)).size);
 if(a<=0||b<=0)throw Error("not admissible");
 if(a!==b){
  numerator*=BigInt(b);denominator*=BigInt(a);const g=gcd(numerator,denominator);
  numerator/=g;denominator/=g;
 }
}
if(numerator!==11420864n||denominator!==10614483n)throw Error("ratio");
```
