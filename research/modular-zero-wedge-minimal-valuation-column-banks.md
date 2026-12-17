# The unique minimal column types for a divisor-order read

The [first 42 atlas](https://github.com/eliottcassidy2000/numerology/blob/46a265188ecf8854df3a4cc3ed9f97152933acd6/papers/hardy-first-42-naturals-proof-atlas.md) identifies row-neighborhood inclusion in the multiplication-zero mask with divisibility. Keep all row types but read only a fixed subset of physical columns. The minimum is exact at every modulus, with and without errors and erasures.

## Clean order and noisy row recovery

For n≥2, take addresses (1≤b≤⌊n/2⌋) and row types the proper divisors d of n, including d=1, the empty type. A column with address b is the predicate (u|d), where (u=n/gcd(b,n)). The available u are divisors of n greater than one (the type n tests nothing on proper divisors). Every proper prime power (u=p^k<n), (k≥1), is necessary. To see this, compare the two rows (p^{k-1}) and (p^k): the **only** predicate on which they differ is (u=p^k). Conversely the prime-power predicates suffice: if d does not divide e, some prime valuation of d exceeds that of e, and a prime-power coordinate witnesses it. Thus restricted row-neighborhood inclusion is exactly divisibility iff every proper prime-power type is present. The same columns recover each named divisor by its exponent digits.

Let a *physical* fixed bank read one unknown named row of this mask, and allow t wrong bits and s known erasures. Put (r=2t+s+1). The exact minimum bank size, when feasible, is
```
r · (sum of prime exponents of n − [n is a prime power]).
```
For the lower bound, each adjacent prime-power row pair above needs r physical coordinates to get distance r, all from that one required type. For the upper bound, select r copies of each required type; any distinct pair of rows differs in at least one such type. The distance condition is necessary and sufficient: two binary words can share a corrupted transcript exactly when their differing positions can be covered by the s erasures and by up to t bit changes from each true word.

## Physical availability and optimal-bank count

A column of type u is (b=(n/u)c) with (1≤c≤⌊u/2⌋) and (gcd(c,u)=1). Thus its exact multiplicity is (m(u)=φ(u)/2) for u>2 and (m(2)=1). It follows that r copies per required type are feasible iff (r≤m(u)) for each required u. The number of optimum physical banks is
```
product over proper prime powers u | n of binom(m(u),r).
```
For n prime the sole row type is known without reads; the empty product is one and every fault budget is vacuous. At n=42 the three necessary types are 2,3,7 with multiplicities 1,1,3, so clean recovery takes three columns in three different banks; no bank can tolerate even one common erased bit, regardless of how many other columns are read. At n=35 the types 5,7 have two and three physical representatives, respectively: one erasure costs four columns, and one wrong bit is impossible. At n=49 only type 7 is required and has three copies, so one wrong bit is correctable.

This rank and readout result applies to the marked multiplication **zero** mask. Relabelling columns without retaining their row signatures, changing to negative-residue bits, or forecasting a physical prime-wheel stop are different problems. The exact shared idea with a one-owner quartic bank is an inseparable adjacent pair that grants only one physical class of witnesses.
