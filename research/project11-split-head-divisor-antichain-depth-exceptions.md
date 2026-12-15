# A divisor antichain for eventual split-head failure

The [fixed-input Presburger construction and dilation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b23e7a12615576d8ea9df81e67f230bd59255143/sources/project11-split-fixed-input-presburger-head-types.md#dilation-removes-the-apparent-good-prime-residue-dependence) and [prime-power stabilization](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b57959380b55ff4c7fd974a603cf78e524ac871b/notes/project11-depth-period-stabilizes-on-power-chains.md) give the generic large-prime outcome. The entire periodic table has a sharper form: it is an antichain of divisors, and only its prime-power divisors can be visible on Witt depth towers.

Write F(B)=1 for nonvanishing in the rational coefficient-type calculation for fixed input. Its eventual period is M, starting at B≥T. Dilation implies F(B)=1 => F(mB)=1 for every positive integer m. For a residue r lifted above T, its multiples modulo M are exactly the multiples of gcd(r,M). Therefore if r is a failing class, every class whose gcd with M is divisible by gcd(r,M) is a failing class. In particular F on the periodic tail depends only on gcd(B,M), not the unit part of the residue.

Let D be the divisibility-minimal divisors d of M for which the class d fails. Then exactly
```
B>=T:   F(B)=1  iff  some d in D divides B.
```
Empty D is allowed. The all-failure case is D={1}. This is equivalence for the tail, not an assertion that the finitely many small B with the same divisor types must agree.

The minimal eventual period is exactly lcm(D), with lcm(empty)=1. That lcm certainly works. Conversely if h is another eventual period, the tail depends on the residue modulo gcd(M,h), by finite cyclic translations and their inverses. For any d in D, start with the failing class d, multiply by a suitable integer if necessary, and use this gcd-period to pass to the divisor gcd(d,gcd(M,h)): in detail the class d modulo the gcd-period fails, so all its multiples do in that modulus; these include gcd(d,gcd(M,h)). Thus this smaller divisor fails in the original table and minimality forces d to divide h. This proves the claimed minimal period.

## Which divisors remain visible in a prime-power tower?

If D does not contain 1, discard every member divisible by two or more distinct primes. Define E as the product of the remaining members p^a (or 1 for an empty product). As D is an antichain, at most one exponent appears for each prime. For each good prime p, outside the source reduction exceptions, and at each depth n with B=p^(n−1)≥T:
```
  p not dividing E:   the terminal scalar vanishes for all such depths;
  p^a exactly dividing E:   it fails precisely when n−1>=a.
```
A prime not dividing E cannot have failed at an earlier depth either, because [the exact depth substitution](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b57959380b55ff4c7fd974a603cf78e524ac871b/notes/project11-depth-period-stabilizes-on-power-chains.md) preserves any nonvanishing witness. For primes dividing E, the tail formula gives the exact activation depth when the relevant powers are already above T; otherwise check the finite prefix. If D={1}, all good primes eventually fail and the table says nothing further about how early.

For example, an abstract failing table with minimal entries {4,6,25} has least period 300. The entry 6 can affect a composite head size but never an actual prime-power head size: E=100. On the periodic tail, 2 and 5 have activation exponent two and every other good prime vanishes. This is an example of the arithmetic compression, not a claim that these particular types arise from an admissible source tuple.

This refines the exact fixed-input comparison by isolating the single-prime activation data rather than excluding every prime dividing a Presburger period. It supplies no uniform bound on T, on E, or on the separate exceptional primes needed to reduce rational coefficient spaces. A useful source test is to seek a genuine split input with a composite minimal divisor type or to bound the single-prime part without determining the entire period.
