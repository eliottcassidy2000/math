# Erdős #7: three slots suffice with prime-power rails

**Status:** PROVED finite auxiliary cover; PROVED restricted obstruction
for one repeated composite modulus; [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7)
remains OPEN. The [two-prime cap and lower bound](erdos7_two_prime_terminal_cap_erdos_20261210.md)
show that cap three cannot work on just two auxiliary primes, even
with powers. Here a third prime closes two leftover rays. The three
primes 5, 7, r suffice for every prime r≥11.

## Construction of a three-multiplicity cover

Write coordinates x in Z_5, y in Z_7. A condition on both coordinates
is one ordinary CRT rule. Take the three residues 0,1,2 modulo 5 and
the three residues 0,1,2 modulo 7 as pure rules. At modulus 35 take
(x,y)=(3,3),(3,4),(3,5). Thus only row 4 and column 6 of the
remaining 2×4 board need attention.

Let K=ceil(r/3)−1. For row 4, follow the 5-adic zero ray of (x−4)/5.
At levels i=1,...,K partition its next digit into pure rules 1,2,3,
a marked survivor 4, and continuation 0. Thus the pure classes are
x≡4+j·5^i (mod 5^{i+1}), j=1,2,3, and the marked class has j=4.
For column 6, follow the 7-adic zero ray of (y−6)/7. At levels
j=1,...,K take digits 1,2,3 as pure rules, mark 4,5,6 as survivors,
and continue through 0. The pure classes are y≡6+k·7^j
(mod 7^{j+1}), k=1,2,3; the marked classes have k=4,5,6.

Each marked 5-class at level i is matched with columns 3,4,5
(three rules modulo 5^{i+1}·7). Each marked 7-class at level j is
matched with row 3 (three rules modulo 5·7^{j+1}). Match each marked
5-class at i with all three marked 7-classes at j (three classes
modulo 5^{i+1}·7^{j+1}). This covers every original grid cell except
possibly at a terminal ray x≡4 mod 5^{K+1} or y≡6 mod 7^{K+1}.

Use the r coordinate only for these rays. Assign residue b=0,...,r−1
to height h=1+floor(b/3)≤K+1. Take the two rules
`n≡b (mod r), n≡4 (mod 5^h)` and
`n≡b (mod r), n≡6 (mod 7^h)`.
Their moduli are r·5^h and r·7^h. Each occurs at most three times.
They cover the whole of both terminal rays. All earlier rule groups
have different moduli across levels and each has multiplicity three.
This gives an ordinary finite cover by moduli coprime to 6. ∎

For r=11, there are 94 rules at 32 distinct moduli, with period
5^4·7^4·11 = 16,506,875. An integer replay marking every residue
in one period gives zero misses and maximum multiplicity 3; the proof
above does not depend on the replay. The conditioned support bound
in the [previous note](erdos7_two_prime_terminal_cap_erdos_20261210.md#addendum-lower-limits-for-multiplicity-three-auxiliary-templates)
also excludes multiplicity two on any three auxiliary primes coprime
to 6 (at {5,7,11} its left side is 15/32, and it decreases with the
primes). So three is optimal if at most three auxiliary primes may be used.

## Application to a one-repeat 3-free fiber

Suppose a cover with moduli coprime to 210 is distinct except for two
classes at a composite modulus A. Take r fresh. Remove one A-class
n≡a mod A. Choose any three distinct divisors of A. For each group
of template rules at the same auxiliary modulus m, assign distinct
divisors d from that list to its at most three classes; lift the rule
by adjoining n≡a mod d. These are distinct moduli md, since the
template primes 5,7,r are disjoint from the input prime support. None
is occupied in the unchanged system. Every point in the removed
branch still meets a lift of a template rule. The result is a cover
of distinct moduli coprime to 6, contrary to
[Hough–Nielsen](https://arxiv.org/abs/1703.02133).

Thus a 3-free fiber with exactly one repeated composite cofactor
used twice **must contain 5 or 7 in its period**, with no synchronized
radix assumption. The next issues are occupied slots at 5 and 7 and
the two-slot problem for prime repeat cofactors. The unfrozen
original odd covering problem is not decided.

## Addendum: a slot criterion when 5 or 7 is already present

For a branch n=a+A t, an auxiliary rule t≡b mod m can be realized
by n≡a+A b mod md for any d|A with gcd(m,A/d)=1. Indeed
gcd(A,md)=d, so md|A(t−b) if and only if m|t−b. Different m
can never collide as output moduli: projection recovers m. For each
m, it is enough that as many admissible, unoccupied divisors are
available as the number of template rules at m. This criterion allows
common primes between the template, A and the unchanged rules.

In particular, suppose the repeated composite modulus A has the
**maximum 5-adic and 7-adic exponents of the entire input** (zero
counts if a prime is absent). If the part of A coprime to 35 has at
least three divisors, the above auxiliary template still removes a
duplicate. For each auxiliary modulus m, form d by taking the entire
prime-power part of A on primes dividing m and multiplying it by one
of three chosen divisors of the part of A coprime to 35. Choose r
fresh, so these factors are coprime and the resulting choices are
admissible and distinct. Every resulting md uses either the new
prime r or a 5- or 7-adic exponent exceeding the input maximum.
Thus no old rule occupies an output modulus. This rules out the
hypothetical 3-free near-cover also when its input contains 5 and 7,
provided their maximum exponents are concentrated on the repeated
modulus. The obstruction in the remaining cases is an occupied-slot
problem, not the lack of a three-slot template.
