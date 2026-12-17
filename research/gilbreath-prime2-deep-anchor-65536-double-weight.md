# A wider shifted Pascal anchor forces 32,196 odd drivers beyond depth 8,388,608

Double the alignment window in the [deep dyadic difference certificate](https://github.com/eliottcassidy2000/math/blob/35c55b9abeb172349f3e93684cfe26901af2d2be/research/gilbreath-prime2-deep-dyadic-difference-weight-anchor.md), retaining D=2^23 and using P=65,536. The actual prime prefix through **151,420,231** certifies these bounds for every subsequent right edge, including arbitrary synthetic positive completions of that prefix:

| Depth at least | Odd entries guaranteed | Alignment attaining the minimum certificate |
|---:|---:|---:|
| 8,388,608 | 32,196 | 13,685 |
| 8,421,376 | 16,031 | 38,157 |
| 8,445,952 | 3,906 | 46,807 |

These guarantees are on distinct low-depth residue classes modulo P in the shifted row, not just the presence of a few extreme entries. In particular the first bound almost doubles the earlier deep mass of 16,055 at the same depth, requiring primes only about 1.24 million farther into the sieve.

The [one-append gap-hole inequality](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md) excludes any old driver of height at most 32,197 strictly before the first listed depth. The identical anchor survives an arbitrary synthetic first append. By the [two-append dominance argument](https://github.com/eliottcassidy2000/math/blob/f41751c5550fa504ac8882206b58c914b3089701/research/gauss-gilbreath-two-append-matching-veto.md), the same height limit excludes a new hole contributed by an old driver through depth 8,388,606, whenever the first append locally preserves the leading 1. Indeed the new driver at i exceeds the next one by at most the old height, and all remaining new terms at depths i+2 and later include those 32,196 odds.

## Exact replay

Run the linked shifted-anchor program with the final call and expected record replaced by:

```js
const got=anchor2([8388608],65536);
const want=[{"D":8388608,"P":65536,"N":8519679,"prime":151420231,
 "cuts":[0,32768,57344],"opts":[[32196,13685],[16031,38157],[3906,46807]]}];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
```

The low Newton transform uses an actual aligned P-block of the fixed difference row. Different nonzero low coordinates cannot spend the same odd driver. This is a permanent necessary fence against high/deep driver dominance, not an upper bound on a driver or on the next actual prime gap, and not indefinite renewal.
