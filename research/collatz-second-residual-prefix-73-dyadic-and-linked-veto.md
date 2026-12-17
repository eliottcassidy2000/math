# The second residual tape cuts at 73 with one linked prime after the dyadic screen

Intersect the [dyadic-only and 20-bit endpoint sieve](https://github.com/eliottcassidy2000/math/blob/a4a0c061fccbb25abf0cb7847b9798777427240a/research/collatz-fixed-83-residual-sharp-prime-and-dyadic-carry-prefilter.md#fewer-dyadic-exponent-bits-and-improved-prefix-depths-78-and-75) with the [prefix-conditioned exponent lookup](https://github.com/eliottcassidy2000/math/blob/fe0ca3655a9c141db67d69b6466d3e6da1ce53e6/research/collatz-83-late-vetoes-first-prefix-prune-at-80.md). Keep final odd count 54 and initially allow arbitrary formal suffixes. The first residual word still cuts at prefix 78: at 77 suffix 001011 passes both dyadic gates, the endpoint check, and all five known linked late-prime gates. But the second residual word cuts at **73**, not 75. Its dyadic screen leaves just four suffixes at 73, and **a single additional linked-prime test, 127,873, rejects all four**. At depth 72 five suffixes still pass even when the full five-prime menu is used. This is sharp for the stated menu, mark relaxation, and fixed odd count.

The four suffixes at 73 are 1101101011, 1110101011, 1111001011, 1111111000. The survivors at 72 are 10011010111, 10101101011, 10110101011, 11011001011, 11110001011. The linked phase only uses the prefix to obtain its ternary mark, so not testing additional legality of the suffix is safe. This does not certify any survivor as an integer tape.

Replay: import `scan` from the last code block of the dyadic note, omitting its final assertions. Import `audit`, `rows`, and `v_pow` from the prefix-conditioned note, removing the two hardcoded checks “phase early” and “sharp suffix cutoff” inside audit. The linked-prime menu is [82241,139969,131071,51199,127873].

```js
function allowed(i,l,P){
 let Cand=scan(rows[i].t[4],l,54).map(x=>x[1]);
 for(const p of P){
  const q=BigInt(p),d=p-(v_pow([6n,0n],(q-1n)/2n,q)[0]===1n?1:-1);
  const S=new Set(audit(rows[i],p,d,l,l).last.map(x=>x[0]));
  Cand=Cand.filter(w=>S.has(w));
 }
 return Cand;
}
const menu=[82241,139969,131071,51199,127873];
if(String(allowed(0,77,menu))!=="001011"||
 String(allowed(1,72,menu))!=="10011010111,10101101011,10110101011,11011001011,11110001011"||
 String(allowed(1,73,[]))!=="1101101011,1110101011,1111001011,1111111000"||
 allowed(1,73,[127873]).length)throw Error("combined cutoff");
```
