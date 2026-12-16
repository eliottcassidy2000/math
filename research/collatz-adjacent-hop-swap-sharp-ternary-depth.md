# Reordering two Collatz hops: the exact missing ternary digit

For the odd-to-odd form of either signed Collatz map, write a hop of duration h=v₂(3n+ε) as the affine map
```
F_h(Y) = 1 + (3Y+1)/2^h,
Y = ε(4n+ε).
```
Read these formulas modulo powers of 3, so denominators are units. Both the shortcut duration and the number of odd steps are unchanged when two adjacent h-values are swapped. Hence the two logarithmic return clocks cannot see the swap. There is an exact endpoint distinction:

If h=a,b (a≠b) is exchanged for b,a and followed by the same r odd hops, then for a common input label the two endpoints differ first at ternary digit
```
r+1                          if a−b is odd,
r+2+v₃(a−b)                  if a−b is even.
```
Here digit 1 is the units digit, and “first” means the first modulus 3^d that distinguishes the two labels. Both words are realizable by positive odd seeds sharing any required starting residue modulo 3^d; this does not mean by the same seed.

## Affine commutator and exact precision

Expand the two compositions. Their linear terms agree and their difference is
```
F_b(F_a(Y)) − F_a(F_b(Y)) = 4(2^(−b) − 2^(−a)).
```
A shared suffix of r hops multiplies this by 3^r times a power of 2. If g=|a−b| is odd then 2^g−1 is a unit at 3. If g is even, writing g=2j gives v₃(4^j−1)=1+v₃(j), either by the binomial expansion (cube the unit 1 mod 3 to add one valuation) or the usual lifting lemma. This proves the exact digit formula. If two input labels already agree mod 3^d, using separate seeds changes neither side of this test mod 3^d. Finite valuation words lift to their usual dyadic cylinders; imposing a common source residue at 3 is independent by CRT.

There are useful sharp costs. To hide a nontrivial adjacent swap modulo 3^D after r common hops, if D≤r every swap is hidden and the shortest pair is (1,2), of duration 3. If D>r, the gap of the two hop lengths must be divisible by 2·3^(D−r−1). The minimum pair duration is therefore 2+2·3^(D−r−1), attained with the smaller duration 1. For example, swapping (1,7) and (7,1) is invisible mod 9 but visible mod 27; a common next hop shifts this to mod 27 versus mod 81.

## A fixed endpoint digit does not shrink the formal ballistic count

This extends the [two last-position carriers](https://github.com/eliottcassidy2000/math/blob/e5e5984a2eb3835adc910c07d1e78691cc0f3129/research/collatz-ternary-endpoint-mark-separates-identical-log-clocks.md) to *every fixed depth* d≥1. Fix two suffixes consisting of (1,2) and (2,1), followed in each case by d−1 hops of length 1. They have equal duration and equal odd count. Their endpoint labels modulo 3^d do not depend on the label entering the suffix, because each hop multiplies input differences by 3 times a unit. The two resulting fixed residue classes agree mod 3^(d−1) and differ mod 3^d.

Fix a prefix length N and take shortcut prefixes with ceil(αN)+C odd steps, α=log_3 2, with the fixed integer C large enough to cover the maximum centered loss in either suffix. Among words of this count, at least one out of each rotation class has nonnegative partial surplus (rotate after a minimum). By Stirling there are Ω_d(2^(H₂(α)N)/N^(3/2)) such prefixes. At their endpoints enough surplus remains to append either suffix while staying nonnegative. Translation to the full length k=N+O_d(1) does not change the order. Thus each of these two fixed endpoint classes, distinguished only in the d-th ternary digit, still supports the full scale Ω_d(2^(H₂(α)k)/k^(3/2)) of the formal ballot-sieve count. If desired, for each finite k both families can have one common exact leading-trit record by the [high-interval synchronization theorem](https://github.com/eliottcassidy2000/math/blob/64ec0a4046cfdb1cacc29b6c595bf8c4c91783f0/research/collatz-all-parity-words-share-one-exact-ternary-digit-block.md). The constants in this construction are not uniform in depth; it does not give an occupancy lower bound on one orbit.

The address is an example of [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): a future step erases the lowest distinguishing digit but moves a surviving difference one digit deeper. It is an explicit bound for a named adjacent interchange, not an assertion that general rearrangements never cancel.
