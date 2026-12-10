# Erdős #7: a spaced power-branch splice for two repeated classes

**Status:** PROVED reduction and restricted nonexistence result; unrestricted
[Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) is OPEN.
This extends the power-branch construction in
[Harrington–Sun–Wong, Theorem 3.2](https://arxiv.org/pdf/2104.00602#page=7),
which uses a prime radix with exponent at most one in the initial system.
The same branch can handle higher powers and composite radices; what
matters is whether its short shifts collide as integer moduli.

## Splice

Suppose a finite cover by odd moduli greater than one repeats exactly one
modulus A, on exactly two distinct residues. Assume A is odd. Suppose each
modulus has the form A^e d with e≥0 and gcd(A,d)=1. By translating and
permuting the first base-A digit, the repeated rules may be placed at
0 and 1 modulo A: the permutation replaces the lowest digit while
preserving all subsequent digits and fixing coordinates prime to A.
This is a permutation on the full CRT period and sends each cylinder to
one with the same modulus. Discard every other A-multiple assigned to
one of these two digits, since it is redundant.

Let r≥3 be a fresh odd prime dividing no modulus. For each remaining rule
with e≥1, form its exponent interval [e,e+r−2], tagged by its cofactor d.
Assume intervals of the same tag are disjoint, and for d=1 none meets
[1,r−1]. Then the original near-distinct cover can be converted to an odd
distinct cover. Its moduli use only primes in the input and r.

**Proof.** Keep the e=0 rules on their original residues, unmodified.
At each stage i=0,...,r−2, keep one pure rule p_i: A^i modulo A^{i+1}.
For each surviving rule a modulo A^e d with e≥1, use at stage i the
modulus A^{e+i}d with congruence conditions
n≡A^i a modulo A^{e+i} and n≡a modulo d.
These agree by CRT. A point divisible by A^i but not A^{i+1} has
n/A^i≠0 mod A. The digit 1 is filled by p_i. For any other nonzero digit,
combine the A-adic coordinate n/A^i and the off-A coordinate n in the
original period by CRT. The original cover must hit this mixed point either
with an unchanged e=0 rule or with one of the surviving A-multiple rules.
In the latter case its stage-i copy hits n by construction. Thus every
nonzero branch at each of these depths is covered.

Finally insert one rule for each j=0,...,r−1 with n≡0 modulo A^j and
n≡j modulo r. Its modulus is A^j r. These rules cover every n divisible
by A^{r−1}. Distinctness now follows from the interval condition, the
separate pure exponents, and freshness of r. This also handles n=0. ∎

## Consequences for odd covers and the 3-adic collision ledger

* With r=3 fresh, two stages suffice. Thus from a 3-free near-cover with a
  repeated synchronized radix A, the full odd distinct conjecture has a
  positive answer if the retained A-multiple blocks have no consecutive
  exponents with the same cofactor and there is no retained pure A² rule.
  Higher powers A³ and beyond are permitted.
* With r≥5 fresh and the whole input free of 3, the output would also
  be free of 3. That is impossible by
  [Hough–Nielsen](https://arxiv.org/abs/1703.02133). Therefore every such
  near-cover must contain either a surviving pure A^e for 2≤e≤r−1 or a
  pair of retained positive exponents e<f at a common cofactor d with
  f−e≤r−2. For prime A, the synchronized radix condition is automatic.
* This applies to a [frozen 3-adic leaf](erdos7_conditioned_sibling_collision_erdos_20261210.md)
  whenever only a single 3-free modulus A repeats and it repeats twice.
  It is a separate constraint from requiring multiplicative pairs s,As
  when projecting further mod a repeated prime A: pairs with exponents
  0 and 1 do not create a shifted-copy collision here, since the e=0
  rules are kept only once. It detects near-collisions *among positive
  exponents* and pure powers, not just the existence of some collision.

**Boundary test.** A pair of retained exponents e and e+r−2 at the same d
produces one repeated output modulus, at the very last shift of the
first and the unshifted copy of the second. At separation r−1 the
intervals are disjoint. This is sharp for the splice as written, not a
necessity for every possible transformation of the input cover. The
unrestricted case of tightly spaced supports or several repeated
cofactors remains outside this argument.
