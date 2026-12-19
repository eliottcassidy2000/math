# Strip comparison powers before charging the short-factor tail

In the threshold-12 three-site pack, the fourth-power anchor is W^4 and has predecessor W^4−1 with sole allowed nonzero retained remainder s=1 or s=5. Across the admissible placements, the [two-short-factor argument](https://github.com/eliottcassidy2000/math/blob/7173f2a6847571576e2757e183ddc3d1e9b24675/research/riemann-erdos935-two-short-factors-log-saving.md) can be strengthened from a log exponent 1/624 to 1/48, using precisely the same fixed-pair height theorem. With s named, the bounds up to X are
```
s=1: O( X^(1/48) (log X)^(-1/48) (log log X)^(5/48) )
s=5: O( X^(1/48) (log X)^(-5/72) (log log X)^(35/72) ).
```
This allows unit discard at the anchor and bounded discard at its predecessor. No existence or exclusion of an entire placement is asserted.

## Separate normalized comparison height from the counting weight

Write W±1=c_± b_±^(12+s) u_±^12, with c_± varying over a finite set. This is the [named short-factor decomposition](https://github.com/eliottcassidy2000/math/blob/65c74602c156a836a9091a739f7fb6c902822174/research/erdos-935-threshold12-fourth-anchor-factor-power-saving.md): distinct factors share no odd primes, and the 2-adic residue, together with bounded discarded primes, can be absorbed into c_±. Keep W−1 and W+1 intact so the difference is exactly 2.

Choose d=3 when s=1 and d=4 when s=5. In both cases d divides 12 and 12+s=1 mod d. Therefore the correct small coefficient for the comparison is **c_± b_±**, not c_± b_±^(12+s):
```
W±1 = (c_± b_±) ( b_±^((12+s−1)/d) u_±^(12/d) )^d .
```
For W in [Y,2Y] the [effective fixed-gap coefficient fence](https://github.com/eliottcassidy2000/math/blob/c0af3e04ee7e4e7dde9e59ee5371e83f0e808b36/research/erdos-higher-full-effective-pointwise-remainder-fence.md), based on the cited Bugeaud–Győry bound, gives
```
max b_± ≫ T_d = (log Y)^(1/(2d−2)) / (log log Y)^((2d−1)/(2d−2)).
```
The counting weight still comes from the **original** exponent 12+s. For whichever side has large b, summing over all integers b (dropping the squarefree restriction) costs
```
Y^(1/12) Σ_(b ≳ T_d) b^(-(12+s)/12) ≪ Y^(1/12) T_d^(-s/12).
```
Each choice determines W, so no extra multiplicity enters. Sum the dyadic bounds to X^(1/4). This proves both estimates. The cubic gives 1/48 for remainder 1; using it also at remainder 5 would leave reduced exponent 2, so the quartic is stronger there.

The [cofactor-weighted selector](https://github.com/eliottcassidy2000/abstract-structures/blob/e1ce425676ecda0119f02d7fc76ddacb690fe69a/abstract-concepts/erdos-935-cofactor-weighted-pell-cutoff.md) suggests keeping the coefficient cost charged to the appropriate marked site. The [dominant monomial squareclass](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/dominant-monomial-squareclasses) and [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) suggest separating the exact gap representative from the reduced power label. The argument does not use the [independent anchor-density sieve](https://github.com/eliottcassidy2000/math/blob/a8f36f8b98bb0bcc57938a32bcdc51a75f020a31/research/littlewood-erdos935-threshold12-factor-and-anchor-little-o.md), which remains a separate source of constraints.

## Stronger power savings when the singleton residue is retained

The later [two-factor determinant bound](https://github.com/eliottcassidy2000/math/blob/e82f7454e76616ba800c8a6fbdd8d893d8293f36/research/erdos935-two-short-factors-determinant-gap.md) supersedes both logarithmic bounds above. Retaining the named remainder gives the following refinement of its counting step. If the two short-factor coefficients are of types c b^(12+s), c' d^(12+t) with c,c' in finite banks and s,t≥1, their contribution up to W≤Y is
```
O(Y^(1/(12 + st/(s+t)))).
```
In a dyadic shell keep b≤Y^(β/s) and d≤Y^(β/t); either large tail costs O(Y^((1−β)/12)), by summing the corresponding full-exponent series. A fixed ordered coefficient pair gives at most one root in the shell by the cited integral determinant argument. Thus the small case costs O(Y^(β(1/s+1/t))). Balancing gives β=1/(1+12/s+12/t). With a common singleton label s, this yields O(X^(1/(48+2s))) starts up to X. In particular the placements where remainder 5 precedes W^4 now have the separate power bound **O(X^(1/58))**; remainder 1 gives O(X^(1/50)). As before these are upper counts, not existence or all-placement exclusions.

The common-label remainder-five specialization was also obtained independently in the contemporaneous [marked refinement](https://github.com/eliottcassidy2000/math/blob/36c7a073a776dfdc7646c05ffac9f263fa9ee010/research/erdos935-remainder-five-determinant-gap.md). The displayed formula here also separates two different coefficient labels.
