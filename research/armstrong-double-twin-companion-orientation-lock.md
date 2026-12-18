# Companion twin orientations synchronize at the Armstrong boundary

**Proved local theorem.** In the [critical-radix unequal-unit chart](https://github.com/eliottcassidy2000/math/blob/20f93b6f2648cad08eb1556519f9edb5d20e8df8/research/armstrong-critical-radix-fixed-shift-complete-classification.md), let A=4(k²+1)², F=A−3, T=A−5, and G_d=A+d², for distinct positive odd digits d with d|2k²+1. Require primality of F,T and of every G_d and its own twin. By [Euler’s forced signs](https://github.com/eliottcassidy2000/math/blob/cb4cc891fd7118829c72a4f59498779b720b9834/research/armstrong-critical-rail-double-twin-forced-orientations.md), the proposed twin is H_d=G_d+ε_d, where ε_d=+2 for 3∤d, and ε_d=−2 for 3|d.

Then a prime packet, at any k≥1, is possible only when **all companions point the same way**. In the upward case every d is ±1 mod 5, and the common parameter satisfies k≡±1 mod 5. In the downward case every d is ±2 mod 5, and k≡0 mod 5. Consequently D with both 3-divisible and 3-coprime digits can never realize the whole double-twin packet, even when all its G_d pass the test without their twins. On the other hand, for each finite r there exist locally admissible packets of r companions with all upward signs and also ones with all downward signs.

## Exact fifth-prime gate

If a digit is a multiple of 5, the carry has no solution since −2 is nonsquare mod 5. For a unit digit let x=d² belong to {1,4} mod 5. The possible A residues for k²=0,1,4 are 4,1,0, respectively. The residue 0 is forbidden by T. Both F and T allow 1 and 4. To retain G_d, x=1 forces A=1, while x=4 forces A=4. At A=1,x=1 the surviving twin sign is +2 only, and at A=4,x=4 the surviving sign is −2 only. This accounts for every mod-5 state. For k≥1 none of these values can equal 5, so the exclusion is unconditional, without small exceptions.

For completeness the full finite local algorithm uses these checks:
1. Each carry prime p dividing L=lcm(D) must be 1 or 3 mod 8, with the allowed p-adic k given by Hensel lifting. At that p, A=1 and for every digit d both 1+d² and 1+d²+ε_d must be nonzero modulo p.
2. At each prime p≤8(r+1) not dividing L, check whether the set {4(k²+1)² : k in F_p} contains a value outside {3,5} ∪ {−d²,−d²−ε_d : d in D}. The fifth-prime criterion above replaces the check at p=5 with a closed form.
3. At primes exceeding 8(r+1) and not dividing L, the 2r+2 quartics have total degree 8(r+1), so cannot cover the field by their roots. The checks are exact on any fixed permissible carry progression. Distinct prime choices combine by CRT for any finite test.

## Both signs have unbounded admissible multiplicity

For r≥1 let E be a common positive multiple of p−1 for all primes p≤8(r+1) other than 3 and 11 (include p=5). For the all-up chart take d_j=11^(Ej), 0≤j<r; for the all-down chart take d_j=3·11^(Ej). Off 3 and 11 and at primes in the finite test, all digits reduce to the singleton d=1 or d=3. The singletons have witnesses for p=2,3,5,7,11,13:
```
p       2  3  5  7  11  13
d=1     0  0  1  1   0   0
d=3     0  1  0  0   2   2
```
At larger primes the singleton's four quartics cannot cover the field. At 3 all required forms survive, and the lower chart may take k=±1 for its carry. If 11 is a carry prime, A=1. The digit residues there are 1,0 in the upper chart and 3,0 in the lower chart; substitution verifies both companion forms. Since −2 is a square mod 11, any required higher carry powers can lift. This proves unbounded local multiplicity, not unbounded occurrence of prime packets.

All required forms are pairwise distinct: successive odd squares differ by at least 8, and the ±2 shifts do not collide. The even-quartic irreducibility proof for F,T and the G_d is in the [prior attachment note](armstrong-critical-radix-twin-attachment-mod-five.md). For H_d the normalized constant (d²+4+ε_d)/4 is greater than 1 (use 3|d for the lower sign), and is not a rational square by its numerator modulo 8. Thus neither type of quadratic factorization is possible, nor a rational linear root. The [polynomial upper sieve](https://arxiv.org/abs/2211.11012) gives O_D(X^(1/4)/(log X)^(2r+2)) for fixed locally feasible D; for inadmissible D only bounded exceptional k could occur, and the mixed-orientation fifth-prime veto has none. Bateman–Horn would make these exponent bounds sharp for the admissible families. This says nothing about the density of unmarked twins or the unmarked Hardy–Littlewood triangle deficit.

## Archive connections used

- [Zsigmondy split at the third step](https://github.com/eliottcassidy2000/math/commit/dbbc83d13b0846c4ca1ef66620f511d43f2ef44d): two similar early values do not identify the mechanisms. Here modulo 3 sets an individual sign, while modulo 5 compares the signs jointly.
- [Petersen–Golay sheet switch](https://github.com/eliottcassidy2000/math/commit/c4eb3515d7ff9295dd79695ec0d63dbf449121c0): an odd K5 relabeling acts on one common sheet, not independently on each edge. The arithmetic translation is the single shared A residue that each digit constrains.
- [Pisano–Moore 5-to-25 exchange](https://github.com/eliottcassidy2000/math/commit/05c684ba42f53102337ca6a224b16557d622beef): the same apparent interchange can lift with different relations. The present mod-5 gate proves a sheet statement; higher carry powers lift instead over 3 and 11 and must not be assigned an order from that gate.
