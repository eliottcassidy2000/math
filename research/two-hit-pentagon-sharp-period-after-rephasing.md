# Period 360 remains sharp when the five prime guards are rephased

Extends [Erdős's fixed-phase obstruction](https://github.com/eliottcassidy2000/math/blob/f57c8c030cdbde184b102b59e0d9a70f3816916f/research/erdos-sierpinski-fixed-pentagon-two-hit-sharp-minimum-period-360.md) and [the period-360 completion](two-hit-prime-cover-period-360-induced-pentagon.md). Fix the five primes 5,151,13,41,7 with their exact orders 4,15,12,20,3, but let all of their phases vary, subject to inducing a five-cycle. Among irredundant complete distinct-prime two-hit covers containing them, the minimum period is still 360, with no restriction on the other primes.

## The two phase orbits

An edge occurs just when the corresponding residues agree modulo the gcd of the orders. Among the 43,200 phase vectors exactly 1,440 have all five vertices of degree two and hence induce C5. The affine group x↦ux+v modulo 60 has exactly two orbits: representative (0,0,3,11,1) of size 960 and representative (0,0,6,14,1) of size 480. To replay this part, enumerate range(o_i) in each coordinate, retain degree 2 at all vertices, then for each surviving vector take the lexicographically smallest comma-separated affine-image string, using u relatively prime to 60 and v from 0 to 59. Every such affine change lifts to any period divisible by 60: choose a unit modulo that period reducing to u modulo 60 by CRT. It takes a residue class modulo d to another residue class modulo d and does not change prime eligibility.

## Capacity audit

For period W and fixed seed, a candidate class may cover neither an old double hit nor all the private phases of any of the five original guards. Its fresh contribution is its intersection with the old holes. For each order d|W compute the largest allowable fresh contribution by direct scan of its d residues. Multiply by an upper bound on the number of available primes of that order, and sum. Primes with exact ord_p(2)=d divide Phi_d(2). Remove all factors p≤2,000,000 (the listed sieve below) with their full multiplicities. The remaining distinct prime factors are each at least 2,000,001, so bound their number by the largest k whose power of that integer does not exceed the residual. No unknown factorization is assumed. Primes in the seed are never counted as additions.

```
period                         60  120  180  240  300
old holes in either orbit      22   44   66   88  110
first orbit cap (looser)        7   31   65   86   59
second orbit individual cap     8   33   69   90   66
second orbit combined cap       8   33   65   74   66
```

In the first orbit the easier test of forbidding old double hits already gives the bound. In the second orbit keep the private-phase restriction. At W=180 the unique available orders 9,10,18, one prime for each, have individual maxima 14,12,10. Enumerate their phase choices simultaneously, including omission of any guard: the union of new sites has size at most 32, not 36. At W=240 the unique available orders 8,10 have maxima 18,16, but their combined maximum is 18, not 34. In each joint test start with the original five guards, add the specified classes, reject any third hit or any seed guard left without a private phase, and count the union of old holes hit. All other primes are still given their separate maxima. This gives the final two exclusions. Together with the witness at 360, this proves the claimed minimum period, not a minimum guard count or coefficient.

Exact small sieve bank (prime, exact order) for divisors of at least one of the five periods:
```
3:2, 7:3, 5:4, 31:5, 17:8, 73:9, 11:10, 13:12, 151:15, 257:16, 19:18, 41:20, 241:24, 601:25, 1801:25, 331:30, 37:36, 109:36, 61681:40, 631:45, 23311:45, 97:48, 673:48, 251:50, 4051:50, 61:60, 1321:60, 100801:75, 101:100, 8101:100, 268501:100, 181:180, 54001:180, 1201:300, 63901:300
```
To reproduce the bank, sieve primes up to 2,000,000, retain those p>2 with 2^3600≡1 mod p, find the least d|3600 with 2^d≡1, and retain the orders dividing at least one of the displayed periods. Obtain Phi_d(2) recursively by dividing 2^d−1 by all earlier Phi_j(2) for j|d. This is an exact integer-capacity calculation.
