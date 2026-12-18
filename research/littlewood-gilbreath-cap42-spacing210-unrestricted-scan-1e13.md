# No sixteen marked primes at reverse cap-42 spacing 210 through 10^13

The [reverse-order guard certificate](https://github.com/eliottcassidy2000/math/blob/b8f7350a6d403e90330df20e4d62145a49810900/research/littlewood-gilbreath-cap42-spacing150-exact-guard-ceiling-89.md#the-reverse-order-needs-spacing-210-and-its-ceiling-is-also-89) makes 210 the first admissible spacing for B then A and gives guard ceiling 89. I tested both that orientation and its common reflection, without fixing histograms or enforcing guards. Neither has even all sixteen marked primes for first start at most 10^13.

Offsets in the base orientation:
```
0,2,44,50,72,78,120,144,210,212,252,264,278,290,330,354
```
Its reflection replaces each h with 354−h and sorts. The output of the wheel-31 scan and subsequent primality veto is:

| Orientation | Wheel classes | Starts after 31 | After 97 | After 997 | All sixteen base-2 strong passes |
| :-- | --: | --: | --: | --: | --: |
| B then A | 2,851,200 | 142,161,639 | 2,356,521 | 3,628 | 0 |
| Common reflection | 2,851,200 | 142,161,551 | 2,358,445 | 3,545 | 0 |

This uses the full interval and no digit restrictions. For exact replay take the [wheel-31 and trial-division program for spacing 150](https://github.com/eliottcassidy2000/math/blob/b0918e33b10f18bc0ebde9056340327b13f8acfb/research/weil-gilbreath-cap42-spacing150-unrestricted-scan-1e13.md), substitute the offset list above and the reflection constant 354, and replace its expected rows by:
```js
const expected=[
 {"W":200560490130,"len":2851200,"small":[],"wheel":142161639,"p97":2356521,"p997":3628,"mr":0,"allPrime":[]},
 {"W":200560490130,"len":2851200,"small":[],"wheel":142161551,"p97":2358445,"p997":3545,"mr":0,"allPrime":[]}
];
```
The explicit trial on small starts handles the possibility of a marked prime equaling a wheel prime. For larger starts a rejected strong test is a compositeness certificate. No claim of primality from base 2 is used.

There are actual fourteen-hit placements among these survivors. At start 8,397,205,815,629 the exceptions are offsets 212 (factor 1031) and 354 (factor 408251); all fourteen other marked values are prime by trial division. The common reflection has a fourteen-hit start 3,397,514,265,217, failing at offsets 102 (factor 2081) and 142 (factor 9157). The two placements also have seven and six unmarked interior primes, respectively, so neither is close to a full consecutiveness certificate merely by repairing the two marked failures. Among the 7,173 starts surviving 997, no placement has more than fourteen marked primes: testing all sixteen coordinates separately gives a maximum of fourteen strong passes in each orientation. This last maximum does not claim that a start rejected earlier cannot have fifteen marked primes.

## Why this was a harder scan

Ignoring the interior guards, the exact singular-series ratio of the reverse 210 shape to the forward 150 shape is
```
12692074807104 / 1997651020625 = 6.353499523...
```
For replay, compute ∏_p (p−ν_210(p))/(p−ν_150(p)), where ν counts distinct marked residues on the corresponding list. Stop at 177: above it no odd prime can divide a nonzero difference in the half-offset list, hence all factors cancel. For example the two occupied counts leave 4 versus 2 unused residues at 11, and 11 versus 7 at 23. This ratio is an exact arithmetic weight of the marked forms; applying it to asymptotic counts would require the prime-tuple conjecture and does not include the cost of making every interloper composite.

This is complementary to the fixed digit wheel: a selector can hit named residues, a guard bank can eliminate the interlopers in a progression, and an exact prime scan can still find no realization up to a large finite height. These three reads answer different questions.
