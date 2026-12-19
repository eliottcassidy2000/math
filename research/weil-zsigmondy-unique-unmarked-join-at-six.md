# Zsigmondy: six is the unique invisible incomparable join

This extends the archive's [21→63 cyclotomic comparison](../05-knowledge/results/zsigmondy_quartic_tetrahedral_63_20261201/README.md) and distinguishes it from the [six-hole wheel and outer S₆ mark](./weil-gilbreath-six-hole-wheel-and-symmetric-outer-mark.md). Here the carrier is a set of prime divisors with their multiplicative-order marks, not a group acting on holes.

Fix coprime integers a>b≥1 and put P_n={primes dividing a^n−b^n}. Each p in P_n is prime to ab. Give it the label d_p=ord_p(a/b), so membership in P_n means exactly d_p|n. The [Bang–Zsigmondy theorem](https://zenodo.org/records/2131326) provides a prime with d_p=n for n≥2 except when n=2 and a+b is a power of two, or when (a,b,n)=(2,1,6).

## Two different meanings of losing a prime

For (a,b)=(2,1), the full support always recovers the exponent by

    n = lcm{ord_p(2) : p∈P_n},

with empty lcm one. A primitive prime gives this away from six. At six, 63=3²·7 has orders 2 and 3, which still join to six. Thus P_m⊆P_n iff m|n, even at the exceptional exponent. What goes missing at six is a *single new prime of order six*, not the index stored across the old marks.

For the n=2 exception in other bases, the loss can be real: if a+b is a power of two, coprimality implies a,b are both odd and 2 already divides a−b. Therefore P_1=P_2 and every mark on that common support has order one. For example 3−1=2 and 3²−1=8. These two arithmetic exceptions are not a 6→2 arrow in one system. They provide separate contrasts with symmetric groups: S₂ loses its group type under Aut, whereas S₆ has a nontrivial enlarged automorphism group and exchanges two-point and matching marks.

## Exact join theorem

For any finite nonempty family of indices n_i, write N=lcm(n_i). Then

    P_N = union_i P_(n_i)

if and only if one of the n_i already equals N, or (a,b,N)=(2,1,6) and the family contains both 2 and 3. Indeed if all n_i are proper divisors of N, a primitive prime at N is in none of their supports. The n=2 exception cannot occur in this case, because the only proper divisor of 2 is one, and a family of ones cannot have lcm 2. At six the strict divisors are 1,2,3, so a family reaching six contains both 2 and 3; they supply precisely the two primes 3 and 7. In particular the incomparable binary join 2∨3=6 at base 2 is the **unique** one for which union of the prime supports needs no new prime. The multiplicity readout still changes: lcm(3,7)=21, not 63, and the missing factor is Φ₆(2)=3, an extra copy of an old prime.

The prime block at 18,540,463 does something different: it adds four holes but the new sibling contributes zero to the apex. The common idea is not a shared evolution law; it is that novelty depends on the readout. Prime support misses the extra multiplicity at six; the Gilbreath apex misses actual added holes; an abstract automorphism group can forget the action on named points. The [archived 7–21–63 ladder](./ternary-7-21-63-ladder-square-sum-and-pythagorean-fibres.md) adds another distinction: 21 is the support product, not a separate Mersenne value, and the square-sum or tournament interpretations do not follow from the join theorem.

On the Fermat ladder, a primitive prime at exponent 2^(j+1) belongs to F_j, but existence of a prime divisor does not prove that it is proper. Zsigmondy's theorem does not rule out a sixth Fermat prime.
