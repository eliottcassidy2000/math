# Thirteen-site four-exception exclusion through twenty trillion

In the residue-zero sector with full gaps 6 or 12 and at most four 12s, twelve remains the exact maximum for actual starts ≤2·10^13. The [ten-trillion check](https://github.com/eliottcassidy2000/math/blob/b5398ec63e88cd44aa00d6a70f9f9fe261cf75e8/research/fermat-gilbreath-blind-cubic-apex-12-13-14-and-ten-trillion-sieve.md) handles the lower range. Between 10 and 20 trillion, the complete sieve of the four 13-site templates again finds **no tuple with all thirteen named sites prime**, even without consecutivity. The all-height bracket stays 12–14 and this does not resolve Gilbreath.

Replay the functions prior to `let T=[]` from the [original exact sieve](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md). Then:

```js
const T=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96],[0,6,12,24,30,36,42,54,66,72,84,90,96],[0,6,12,18,30,36,42,48,60,72,78,90,96]];
for(let b=10;b<20;b++)for(const L of T)
 if(search(L,b*1e12+1,(b+1)*1e12).length)throw Error("nonempty block "+b);
```

All test integers remain below the seven-base deterministic threshold, and below the exact-integer range of the enumeration arithmetic (only modular powering needs BigInt). The earlier verified twelve-site start is 3,009,013,774,379.
