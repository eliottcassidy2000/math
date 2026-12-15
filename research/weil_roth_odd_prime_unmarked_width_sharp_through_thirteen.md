# The unmarked odd-prime moment width is also sharp at 5, 7, 11 and 13

The [one-mark-per-residue chart](https://github.com/eliottcassidy2000/math/blob/ba7b65bf5ea30c0939d62e6f6aa254b853bc3f13/research/roth_odd_prime_power_sum_full_residue_marked_chart_20261215.md) realizes the first p power sums of any compatible target with p²+1 inputs. It proves sharpness for marked charts at every odd prime and without marks at p=3. Here a common finite-precision obstruction proves the **unmarked** width p²+1 also at p=5,7,11,13.

For each of these primes, even p² unmarked inputs cannot produce the target
```
P_j = 0 mod p²             (1 ≤ j ≤ p−2)
P_(p−1) = −p mod p²
P_p = p−2p² mod p³.
```
These are compatible at the necessary first level. The proof combines exact reduction and a small enumeration of weak compositions, not a scan over individual tapes. No claim at larger primes is made.

## Missing-residue projection

The first p−1 moments modulo p force all nonzero residue occupancies to be multiples of p by invertibility of their power matrix. Since the total is p², the zero occupancy is a multiple too. Thus write the occupancies as p k_s, where the k_s are nonnegative integers of sum p. At least one of them is zero: otherwise all are one and the top moment is zero modulo p² rather than p. The pth moment modulo p² now forces Σ_s k_s s=1 mod p, by the same scaling as the marked-chart argument.

Fix such a vector k and use integer representatives 0,…,p−1. Let A_j be the target divided by p modulo p for j<p, and B=(P_p−p)/p² mod p for the last coordinate. At one further digit, the seed-subtracted target is
```
R_j=A_j−Σ_s k_s s^j                  (j<p),
R_p=B−(Σ_s k_s s^p−1)/p              (last coordinate).
```
Changing any entry of residue s by p h adds h times
```
v_s = (1,2s,…,(p−1)s^(p−2),s^(p−1))
```
to that normalized correction. These p vectors are a scaled Vandermonde basis. For each r, its dual coordinate ℓ_r is evaluation against the polynomial 1−(s−r)^(p−1): on a vector R this is
```
ℓ_r(R)=R_1 − Σ_(j=1)^(p−1) r^(p−j) R_j/j − R_p.
```
At every missing class r one must have ℓ_r(R)=0; those conditions are also sufficient for the stated finite precisions because they exactly test the span of the occupied columns. This does not assert arbitrary-depth liftability on a singular residue family.

For the displayed target, ℓ_r(A_1,…,A_(p−1),B)=2−r. Expanding (s−r)^p with binom(p,j)/p≡(−1)^(j−1)/j shows that the corresponding seed coordinate equals
```
1−r − (Σ_s k_s (s−r)^p−1)/p   mod p.
```
Consequently an occupied-family repair is possible at this finite level **iff**, for every r with k_r=0,
```
Σ_s k_s (s−r)^p ≡ 1−p mod p².
```
This is the same algebraic criterion at each odd prime and only depends on the occupancy vector. At width p², all other first-level lower-moment labels already permit a full-residue seed: the minimum positive counts in the prescribed residue classes, including zero, sum to a multiple of p strictly below p² unless every residue count is zero mod p. In the nonzero-label case at least p spare slots remain; add p entries of one chosen residue to fix the top seed bit and use zeros for any balance. When all counts are zero mod p and the top seed bit is zero, all k_s=1 already works. Thus only the singular nonzero-top seed labels need this test.

## Exact replay

Enumerate every weak composition k of p into p parts with the indicated first moment. For each, reject if one missing class fails the last congruence. The number of families is (binom(2p−1,p−1)−1)/p: for a nontrivial pth-root character the generating product in the composition variable is 1/(1−z^p), whose coefficient at z^p is one. This gives an independent check of the enumeration count.

| p | eligible families | families satisfying every missing-class test | unmarked width |
|---:|---:|---:|---:|
| 3 | 3 | 0 | 10 |
| 5 | 25 | 0 | 26 |
| 7 | 245 | 0 | 50 |
| 11 | 32,065 | 0 | 122 |
| 13 | 400,023 | 0 | 170 |

A concise integer-only replay:
```text
for p in [3,5,7,11,13]:
  precompute U[r,s] = powmod(s-r,p,p*p)
  for every nonnegative k[0..p-1] summing to p:
    if sum(s*k[s]) % p != 1: continue
    assert some r with k[r]==0 has sum(k[s]*U[r,s]) % (p*p) != p*p+1-p
```
An independent replay used the actual derivative columns and the dual coordinates before simplifying to the last congruence. Failure at p² also excludes every shorter length by zero padding. Upper bounds use the existing marked chart. None of these equalities adds an allowed slip or a terminal row in the released Roth argument.

The [six-entry dyadic lift](https://github.com/eliottcassidy2000/math/blob/f90779e78a343fd982c2b885443341520f17aa12/research/weil_roth_dyadic_moment_mixed_parity_without_table.md) similarly separates a nonsingular seed from a singular residue family, but its normalization is different. The [named fifth-moment chart](https://github.com/eliottcassidy2000/math/blob/1e85734b9d14141bcda492b65e8301d8533439c9/research/five-dyadic-moments-factorial-marked-chart.md) changes the degree and keeps a factorial precision lattice. [The marked Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4a0400ca252de970d305e5c00a20697b986c1c08/abstract-concepts/frobenius-moment-normalization-one-mark-per-residue.md) supplies the retained-coordinate convention. Here the additional work is exactly why the omitted marks cannot be recovered even by choosing a different occupancy.
