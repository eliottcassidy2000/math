# Obstinate pairs at every even gap do not give primes at every gap

The [independently shifted 7/13 split](https://github.com/eliottcassidy2000/math/blob/8e8ac19076a7263e4f64940adb678860660d2e18/research/hadamard-brier240-obstinate-pairs-every-even-gap.md) gives composite absolute differences from powers of two at every even separation. In the fixed ordering (plus bank B on N, minus bank A on N+h), there are nevertheless **5,760 explicit congruence classes of even gaps** where *both* coordinates are forced composite, for **every** one of the 24 base templates and every compatible shift. This complements the [gap-two prime upper result](https://github.com/eliottcassidy2000/math/blob/1f395a1d02ed1264311a96e4599a9bc1379bb826/research/erdos-brier240-prime-upper-twin-obstinate-orbits.md), not a restriction on all possible obstinate constructions.

## Build a common obstruction

The union of minus primes is A*={3,5,17,97,241,257,673}. The union of plus primes is B*={3,7,11,13,31,41,61,151,331,1321,394783681,4278255361,4562284561,46908728641}. They meet only at 3. Choose u and v of opposite parity and impose the following conditions on h:
```
h ≡ 0 (mod 2);
h ≡ 2^u (mod every prime in A*);
h ≡ −2^v (mod every prime in B*).
```
They agree at 3. The doubling periods on the two unions are 48 and 240, so these give 48·240/2=5,760 distinct classes modulo twice the product of the 21 primes.

Write the two additive charts as N+h≡2^(r_p+t_A) on A and N≡2^(s_p+t_B) on B. The 3-marks are r₃=0 and s₃=1. Since h is nonzero mod 3, the only compatible nonzero residues of N and N+h are N≡−h, N+h≡h mod 3. Hence t_A and t_B have the same parity. More precisely, u−t_A is odd, and v−t_B is even:

- The minus cover at exponent u−t_A must hit some prime p≠3, since its 3-row only hits even exponents. Then N+h ≡ 2^(r_p+t_A)=2^u≡h mod p, so **p divides N**.
- The plus cover at exponent v−t_B must hit q≠3, since its 3-row only hits odd exponents. Then N≡2^(s_q+t_B)=2^v≡−h mod q, so **q divides N+h**.

Both factors are proper for all sufficiently large members of any of the glued progressions. The proof needs no census of shift choices. The shared phase that permits gluing is exactly what selects the opposite-lane divisor.

For u=1,v=0 the least nonnegative gap is
```
h = 1259117191279529383137438774444799658736479696533464733822793134682
M = 3819322135456913970446431371611827555384389351395338290281947874370
```
Any nonnegative multiple of M can be added to this gap. This is an obstruction to prime upgrades *inside this marked bank family*, not a bound or nonexistence statement about prime pairs in general.
