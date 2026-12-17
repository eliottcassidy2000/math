# Four-exception thirteen-site exclusion through thirty-five trillion

For consecutive primes in the full-gap alphabet {6,12} with at most four 12s, the exact maximum for starts up to (35\cdot10^{12}) is **twelve primes**. The [previous finite check](https://github.com/eliottcassidy2000/math/blob/96f29e72e24b3469c735800d1d004f4a76842dce/research/fermat-gilbreath-thirteen-site-exclusion-through-twenty-trillion.md) covers starts through twenty trillion. The exhaustive extension on the closed integer interval [20,000,000,000,001, 35,000,000,000,000] finds zero all-prime marked tuples on every one of the four thirteen-site templates, even without imposing consecutivity. This does not prove anything at the prime-2 wall or change the all-height bracket 12–14.

Use the exact [CRT and deterministic primality functions](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md) before `let T=[]`, then run:

```js
const T=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96],[0,6,12,24,30,36,42,54,66,72,84,90,96],[0,6,12,18,30,36,42,48,60,72,78,90,96]];
const observed=T.map(L=>search(L,20000000000001,35000000000000));
if(JSON.stringify(observed)!=="[[],[],[],[]]")throw Error(JSON.stringify(observed));
```

The largest tested number is below the established deterministic seven-base threshold. The [attained maximum twelve](https://github.com/eliottcassidy2000/math/blob/2f00e0ebf9e96bdf427e16cc7711d2f34a981e7e/research/fermat-gilbreath-actual-twelve-four-exception-five-trillion.md) still comes from the start 3,009,013,774,379. The [guard ranking crossover](https://github.com/eliottcassidy2000/math/blob/6e4e151f0e9400ed16f65e39a963449192557972/research/fermat-gilbreath-thirteen-site-guard-tail-reverses-at-1427.md) is separate: it ranks phases by small-prime guards, not observed prime occurrence.