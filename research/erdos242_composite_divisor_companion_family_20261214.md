# A whole divisor family of explicit Erdős–Straus rows

[Hadamard’s companion port](https://github.com/eliottcassidy2000/math/commit/9f4db27475fe9ca68619d37bd6981de325281d19) gives a second explicit denominator from a prime factor of (p+1)/2 congruent to 3 modulo 4. The companion extends to **all appropriate divisors, including composite ones**, with no test of primality on the residual port. This gives an exact arithmetic description of both the size and the blind core of this family.

Let p≡1 mod 4 be an odd prime (the identity also works for composite p in this class). Set N=(p+1)/2. For **every divisor r of N with r≡3 mod 4**, write d=N/r and set
```
m = 2d+1,
X = d(r+1)/2 = (p+m)/4,
Y = pX,
Z = p(r+1)/4 = pX/(2d).
```
All three are positive integers, and \(4/p=1/X+1/Y+1/Z\), because \(4X=p+2d+1\). The parameter r may be prime or composite; d and m need not be prime either. Since r≥3, p=2dr−1>2d, so X<Z≤Y and different r’s give distinct smallest denominators and hence distinct unordered decompositions.

For p≡1 mod 8, N≡1 mod 4, so r≡3 is equivalent to d≡3. Taking d=q prime recovers the announced companion with m=2q+1. For p≡5 mod 8, choose r=N and d=1 to get the familiar residual 3 without any factoring. As a concrete genuinely composite-divisor addition on the hard progression, p=13441 has N=6721=11·13·47. Choose r=47 and d=143: m=287 and the denominators are 3432, 46129512, and 161292. The smaller denominator really is 3432, so this is not just a permutation of a prime-d companion row.

## Exact count and elementary statistical consequence

The number of distinct decompositions in this particular family is
```
A(N) = (tau(N) - sum_(r|N) chi_4(r))/2.
```
The signed divisor sum factors. A prime ≡1 mod 4 with exponent a contributes a+1; a prime ≡3 mod 4 contributes 0 at odd exponent and 1 at even exponent. Hence A(N)=tau(N)/2 whenever one prime ≡3 mod 4 has odd valuation. More generally, as soon as any such prime divides N, exactly half the squarefree divisors have the correct parity, giving **at least 2^(omega(N)-1) distinct rows**. The family fails to supply even one row if and only if every prime factor of N is 1 mod 4.

For primes in p≡1 mod 840, force divisibility by any of a fixed finite bank of primes ℓ≡3 mod 4 not dividing 840. The condition ℓ|N is the single nonzero input residue p≡−1 mod ℓ. CRT and the prime number theorem in fixed progressions give the exact limiting fraction covered by at least one of these divisibilities:
```
1 - product_(ell in bank) (1 - 1/(ell-1)).
```
The product tends to zero as the bank grows, by the divergence of reciprocal primes in that progression. Moreover, the count of these bank divisibilities has the independent Bernoulli limit for any fixed bank. Its mean tends to infinity as the bank grows and its variance is at most its mean. Thus for any fixed K, almost every input prime in the hard progression has at least 2^K different companion rows, taking the prime limit and then the bank limit. This needs no factorization-free claim for the complement: the exact alternating-square structure of N remains a genuine blind core. Other denominator families may still solve those inputs.

This is exponential in the number of inspected distinct factors, whereas restricting d to the prime factors reads only a linear list from the same divisor lattice. No conclusion about every prime follows.
