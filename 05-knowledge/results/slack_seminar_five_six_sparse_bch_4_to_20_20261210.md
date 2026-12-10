# Five- and six-sparse binary BCH encoders in every degree 4–20

This extends [Euler's degree-eight distance-six construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796860845621079?thread_ts=1796855245.499679) to every degree s=4,…,20. At n=2^s−1 the witness gives a five-sparse [n,n−2s,5] encoder and a six-sparse [n+1,n−2s,6] encoder after extension. These are BCH parameters; no unrestricted optimal-length claim is needed.

| s | field polynomial (hex bitmask) | five taps | extension step |
|---:|:---|:---|---:|
| 4 | 13 | 0, 1, 2, 9, 13 | 1 |
| 5 | 25 | 0, 1, 4, 19, 22 | 3 |
| 6 | 43 | 0, 11, 22, 47, 10 | 11 |
| 7 | 83 | 0, 5, 10, 81, 36 | 5 |
| 8 | 11d | 0, 1, 2, 96, 62 | 1 |
| 9 | 211 | 0, 1, 2, 402, 340 | 1 |
| 10 | 409 | 0, 13, 26, 813, 292 | 13 |
| 11 | 805 | 0, 5, 10, 31, 547 | 5 |
| 12 | 1053 | 0, 31, 62, 2367, 2054 | 31 |
| 13 | 201b | 0, 1, 2, 5474, 118 | 1 |
| 14 | 402b | 0, 35, 70, 759, 241 | 35 |
| 15 | 8003 | 0, 17, 34, 5430, 15185 | 17 |
| 16 | 1002d | 0, 13, 26, 15788, 2296 | 13 |
| 17 | 20009 | 0, 5, 10, 33275, 82224 | 5 |
| 18 | 40027 | 0, 13, 26, 152792, 906 | 13 |
| 19 | 80027 | 0, 1, 2, 518981, 331056 | 1 |
| 20 | 100009 | 0, 17, 34, 754317, 292864 | 17 |

The [standalone integer replay](../../04-computation/slack_seminar_five_six_sparse_bch_4_to_20_20261210.cjs) verifies primitivity and every root of each five-tap word among all nonzero field elements. The roots are exactly the two binary Frobenius orbits of α and α³. It also verifies each extension step is coprime to n and gives exactly six surviving taps upon multiplication by 1+X^step.

## Search as a quadratic, then one exceptional shape

Try taps (0,a,2a,u,v). Put β=α^a and S=1+β+β², T=1+β³+β⁶. The unknown field elements y=α^u and z=α^v must satisfy y+z=S, y³+z³=T. For S≠0, write w=y/S. Then w²+w=1+T/S³; solve by a single pretabulated Artin–Schreier map. This avoids searching pairs of exponents. Discard degenerate supports and check all roots. At s=5 the successful shape instead has two pairs spaced by 3, not a length-three progression; the same multiplication has the necessary two cancellations.

## From roots to sparse encoders

The gcd of f with X^n−1 has degree 2s. Any n−2s independent shifts give the BCH code, for example the first n−2s. Each output coordinate is used by at most five shifts. The four consecutive positive root exponents 1,2,3,4 exclude words of weight at most four by Vandermonde; f has weight five.

The shifted product g=(1+X^step)f generates the even subcode, due to the extra root 1 and gcd(step,n)=1. Its shift relations are the constant and trace evaluations attached to root exponents 1 and 3. The restriction of that relation space to any five coordinates is surjective: a dependence among the evaluation columns would have roots at exponents 0,1,3, and squaring adds 2 and 4, so five consecutive Vandermonde checks rule it out. Thus deleting any five designated shifts preserves the span. Assign a distinct deleted g-shift to each of the five taps of f (each tap has six eligible shifts, so Hall applies). Select an even basis from the shifts left, then add f with a new last coordinate 1. This is the parity extension and uses each old output at most six times, the new output once. Minimum distance is exactly six.

