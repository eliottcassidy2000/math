# Fatal-pair spectra of minimum guard banks on the span-116 witnesses

The [one-erasure census](https://github.com/eliottcassidy2000/math/blob/464224edc1fdd009bc56e0331a2693e0699dff64/research/gilbreath-span116-one-erasure-guard-pareto-census.md) minimizes the number of guards for each witness. None of the ten witnesses can guarantee survival of two lost reports. Here is the exact ambiguity that remains: count the *distinct pairs of selected guards* whose simultaneous erasure leaves at least one hole uncertified.

With the smallest possible guard count for each witness, **the earliest witness wins under either parity convention if two guards are lost uniformly at random**. Its best failure rates are 62/2016 (erasable parity) and 37/1128 (trusted parity). Minimizing the *absolute number* of fatal pairs gives different starts: 51,859,201,762,751 has 60 in the erasable-parity model, and 42,409,612,853,081 has 36 in the trusted-parity model. The bank sizes differ, so these absolute minima do not minimize the probabilities.

A term k:n means exactly n of the count-optimal banks have k fatal pairs.

| Start | Erasable parity spectrum | Trusted parity spectrum |
|---|---|---|
| 16826490626111 | 62:835884417024, 64:417942208512 | 37:4353564672, 38:19591041024, 39:16325867520, 40:3809369088 |
| 19095913054601 | 63:60466176, 64:241864704 | 40:279936 |
| 23140858919561 | 65:1253826625536, 66:2507653251072 | 40:3359232 |
| 27622862557001 | 64:10030613004288 | 38:3023308800, 39:7255941120, 40:7255941120, 41:9674588160 |
| 37731534065831 | 63:1289945088, 64:5159780352 | 40:248832, 41:248832, 42:248832, 43:248832 |
| 40155994030331 | 66:5159780352, 67:15479341056, 68:10319560704 | 43:45349632 |
| 41504695464041 | 62:45137758519296, 63:315964309635072, 64:631928619270144, 65:361102068154368 | 41:1057916215296 |
| 42409612853081 | 62:4353564672, 63:26121388032, 64:21767823360, 65:26121388032 | 36:6718464, 37:53747712, 38:73903104, 39:40310784 |
| 48366667156421 | 63:550376570880, 64:2201506283520, 65:1651129712640 | 38:238878720, 39:238878720 |
| 51859201762751 | 60:117546246144, 62:235092492288 | 39:45349632, 40:45349632 |

## Counting rule

A pair is fatal iff it is the entire selected divisor set for some hole. Multiple holes can name the same pair, so counting two-covered holes alone is not enough. The same pair can recur only if its prime product divides a nonzero difference of omitted offsets, hence only if that product is at most 116.

Factor each omitted value as in the linked census. Force the two factors of every two-factor hole. Keep as shared any unforced prime occurring at **two or more holes in the entire tape**, provided it can help meet at least one residual deficit. Do not define shared using the deficient rows alone: a guard chosen to help one row can also break a fatal pair in a row that was already covered. At a fixed shared core, fill each deficit with the minimum number of globally private primes. The number of ways is the product of the corresponding binomial coefficients.

For each core, count distinct two-factor pairs among rows with exactly two forced-or-core factors, then add one per hole that requires private completion. Such a hole finishes with exactly two selected guards and at least one globally private prime, so its pair is distinct from every other hole's. Rows covered at depth at least three do not contribute. The sum is independent of the choice of private completion. Keep only cores minimizing the bank size, accumulating their binomial multiplicities by that sum. This also reproduces the earlier count-optimal bank totals in all twenty cases. In particular the odd-only last witness splits evenly into 39 and 40 fatal pairs; classifying privacy only on deficient rows incorrectly merges them.

The result compares known witnesses and guard failures; it makes no claim about the leading Gilbreath column.
