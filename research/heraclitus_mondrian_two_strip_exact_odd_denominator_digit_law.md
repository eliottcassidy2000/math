# An exact base-p digit law for the odd grid denominators of the Mondrian ladders

The [two-strip grid-growth theorem](https://github.com/eliottcassidy2000/math/blob/7bff76e22f904f9f4821df491ee2c2721367ab30/research/ramanujan-mondrian-two-frame-grid-exact-exponential-growth.md) establishes the exponential rate of the primitive side. Here is an exact local read of each odd prime power, which shows why replacing the odd part by a full lcm can overcount even among large primes.

The [concurrent independent parity calculation](https://github.com/eliottcassidy2000/math/blob/528fbfc9faea1675897ce946071ce099/research/mondrian-two-strip-exact-odd-prime-denominator-digit-parity.md) obtained the same clean-prime law. Here the inherited seed terms and the finite interval formula also cover the exceptional range directly.

Fix a rational seed with m tiles and grow by the standard two-strip move to n≡m mod 2. Let D_n be the primitive integer side of this marked profile, and let p be odd. For t≥0 set
```
A_p(t) = number of j≥1 with floor(t/p^j) odd.
```
It can also be read as the number of odd base-p prefix sums after successively dropping trailing digits (not counting the original untruncated number). Let N_e and N_o denote the even and odd members of {n−1,n}.

## Exact valuation from an alternating prefix

For every alternating product of factors in [s,N], with the same parity as N in the denominator, its signed p-adic *denominator* valuation before clipping at zero is
```
(-1)^N [ A_p(s−1) − A_p(N) ].
```
In fact Σ_(i≤t) (−1)^i v_p(i)=−A_p(t): for each p^j the multiples have alternating parity, starting odd. Subtract the two prefixes. This accounts for cancellation rather than estimating it by one per power.

For the two-strip construction, after the seed, the two tile types born at each k=m+2,m+4,…,n have starting factors k and k−1 for both axes. The terminal factor is n−1 for widths and n for heights. Across all born tiles, the interval's preceding index t=s−1 therefore takes every value m,…,n−1 on each axis. The maximum denominator valuation across born tiles is exactly
```
max(0, max_(m≤t<n) A_p(t) − A_p(N_e),
       A_p(N_o) − min_(m≤t<n) A_p(t)).
```
For n=m there are no born tiles; omit this part. For inherited tiles, take the maximum signed denominator valuation among seed widths and add the alternating-product correction for [m,n−1]; for heights do the same with [m+1,n]. Maximize over these two inherited contributions and the born contributions. This is the exact v_p(D_n). Dimension denominators suffice for coordinates, by summing widths or heights along any generic slice through the relevant tile. The argument also applies after pairing steps of the one-strip transpose ladder, with its appropriate fixed seed for each parity.

## Closed form away from the finite seed exceptions

If p>m, p divides no seed coordinate denominator, p≤n, and p does not divide n, put a=floor(log_p n) (the largest exponent with p^a≤n). The interval [m,n−1] contains both p^a and p^a−1. At these points A_p equals a and 0, respectively, since p is odd. No intermediate value can exceed a. Also A_p(n−1)=A_p(n) and the inherited terms cannot exceed the born maximum. Hence
```
v_p(D_n) = max(A_p(n), a − A_p(n)).
```
This uses only the parities of the base-p prefixes, and lies between ceil(a/2) and a. In the range p²≤n<p³, p>m and p not dividing n or the seed denominator, p² survives **exactly when** floor(n/p) and floor(n/p²) have the same parity. Otherwise only one copy of p survives. For the 42-tile seed, p=43 survives squared at n=1890 (floors 43 and 1), but only to the first power at n=1894 (floors 44 and 1). The odd part of lcm(1,…,n) is thus only an upper bound even well outside the seed prime set.

Nothing here is a lower bound for the primitive side of all possible perfect tilings. It is an exact calculation for the named frames. I compared the interval formula to direct reduced rational width and height transport on the published 42-tile dimensions through n=200: 3,600 odd-prime comparisons, including 1,308 checks of the closed form.
