# The first cubic prime-wheel repair of a two-layer Pascal extremizer

Read the [inverse row mark atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/0fbfa82b7f8df9249bb465e55f3c0341256fbf39), [sharp Pascal heights](https://github.com/eliottcassidy2000/math/blob/626101806c8f0bc32dadbd04f1325c2ba12982ff/research/hadamard_gilbreath_left_run_simplex_height_20261214.md), and [Hardy's quadratic prime screen](https://github.com/eliottcassidy2000/math/blob/1e1396370d14c05afb946fc87920e2fd4281f4a5/research/gilbreath_depth_two_increasing_gap_quadratic.md) (see also that commit). Here a full pair of right layers followed by ties gives a cubic pattern of prime offsets.

Let integral half-gaps be A+Bj+C binom(j,2) for j>=0, A,B,C positive. The right winner mask consists of two strict layers followed by ties. Relative source offsets after doubling the gaps are
```
F(j)=2Aj+Bj(j-1)+(C/3)j(j-1)(j-2).
```
Call the family globally admissible when every finite prefix omits some residue at every prime; this makes no prime occurrence assertion.

**The raw extremizer and its first repair.** With (A,B,C)=(1,1,1), F(j)=(j^3+5j)/3. Precisely the prime tests 3 and 5 fail on the full family, already in the first five labels. Scaling the whole pattern by 15 repairs it. But a smaller change is to choose (1,4,3), giving exactly F(j)=j^2(j+1). This is even and has the collision j=0,-1 at every odd prime. Thus it is globally admissible without scaling the starting half-gap of one. It is the lexicographically least admissible (C,B,A). It also minimizes the span among globally admissible positive two-layer marks for every number w>=6 of gaps: its half-span is w+4 binom(w,2)+3 binom(w,3).

Proof of the tests. Modulo 3, if 3 does not divide C then moving j by 3 shifts F by 2C modulo 3, so all residues occur. If 3 divides C, the cubic term is zero modulo 3 and the remaining quadratic is non-surjective precisely when B is nonzero modulo 3 or A and B are both zero there. For p>=5, 6 times the unscaled sum of half-gaps is Cj^3+3(B-C)j^2+(6A-3B+2C)j. When p does not divide C, completing the cube shows that the depressed linear coefficient is zero precisely when
```
D=6AC+3BC-C^2-3B^2 = 0 mod p.
```
A depressed cubic x^3+b x with b nonzero modulo p>=5 cannot permute: a collision of distinct inputs requires x^2+xy+y^2=-b. This nonzero-level nonsingular binary quadratic has p minus a quadratic-character sign solutions (complete the square and count pairs on a nonzero product); at most two are diagonal. When b=0, the cube permutes just when p=2 mod 3. When p divides C, apply the elementary quadratic/linear test instead.

For C=3 and B=1 or 2, D=3(6A-1); the odd number 6A-1 has some prime p=2 mod 3, necessarily p>=5, forcing failure. For B=3 the test at 3 forces A to be a multiple of 3, and D=9(2A-1); again 2A-1 is odd and 2 mod 3. Thus B>=4 at the least possible C=3, and A=1 works. Any larger admissible C is at least 6; even taking A=B=1 then loses at least 3(binomial(w,3)-binomial(w,2)) in half-span for w>=6. No claim of minimum is made among finite-prefix-only admissible patterns.

The result gives a wheel-safe integral completion of the Pascal extremizer. It does not prove the offsets are consecutive prime positions, or even that a translated finite tuple consists of primes. Direct residue replay through 251 matched the stated failure sets for (1,1,1) and (1,4,3).
