# Four consecutive odd moduli, the 3/4 rail, and what the aliquot read retains

The input is the marked offset bank p−2,p+2,p,p+4. The archive inputs are [Collatz rational approximants on the Riemann sphere](https://github.com/eliottcassidy2000/math/commit/75688201c54f72d7da4aa352f4cbaa100a823fca), the [marked odd-modulus rail](https://github.com/eliottcassidy2000/math/commit/7e65e29f6da905e3e31f3331fbb2780aee93410a), [Beal's Legendre normalization](https://github.com/eliottcassidy2000/math/commit/9fdd8d043a789a6e9cb27113a5a78e110d3c296f), [the prime-weighted aliquot atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/e4ed66c8bf62b7e0a89fee973790204e5d19b89c), and the [Beal equation ledger](https://github.com/eliottcassidy2000/numerology/blob/4b549f71230fd4ae51077a0256a7e3fc62889bd8/papers/beal-2026-12-14-equation-number-ledger.md).

## One quartet; exactly the marked multiplier and a Legendre value

For x=p−2, y=p+2, z=p, w=p+4 define the marked cross ratio
```
[x,y;z,w] = (x−z)(y−w)/((x−w)(y−z)) = −1/3.
```
Its six reorderings give −1/3, −3, 4/3, 3/4, 4, 1/4. Thus the odd-table rail multiplier 3/4 is **literally** in its anharmonic orbit. Periodically relabeling a quartet is not performing a Collatz step: on the integer marked rail the step h→3h/4 still requires 4|h. In the archive the source modulus and entry are 8h±1 and 6h±1, so the latter becomes the next modulus only under that guard.

On the Riemann sphere, p→∞ makes all four entries tend to ∞. Evaluating the cross-ratio expression on the fully collapsed quadruple would be undefined. In the reciprocal coordinate t=1/p, the four entries are t/(1+st) for s=−2,2,0,4. Their first jet is identical; (t/(1+st)−t)/t²=−s/(1+st) retains the different offsets in the second jet. The limit of the *marked family* therefore retains the cross ratio, while the collapsed point has no unique value: a different offset shape such as 0,1,2,4 has a different cross ratio and the same unmarked limit. This gives an exact instance of retaining a direction at an undefined expression, not assigning a value to ∞−∞.

At λ=3/4, the Legendre expression from [the Beal coordinate change](https://github.com/eliottcassidy2000/math/commit/9fdd8d043a789a6e9cb27113a5a78e110d3c296f) has
```
j(λ) = 16·13³/9,
j(λ)−1728 = 16·35²/9,
D = 1−j(λ)/1728 = −1225/972.
```
The cubic and square equality behind these is **13³=35²+972**, a pairwise coprime sum with 972=2²·3⁵. Thus 13 comes from 4²−4·3+3², while 35 comes from the involution factors (λ+1)(λ−2)(2λ−1); after clearing denominators they produce exactly the square displacement from j=1728. In good characteristics the four-mark shape becomes harmonic at 5 and 7 (λ=2 or −1, respectively) and has j=0 at 13. This does not identify the 13 here with a frequency-overlap numerator or give a Beal counterexample: the terms have smaller prime orders.

## Exact CRT seam for the four odd tables

For prime p≥5 the four moduli are distinct and odd. Every pairwise gcd is one except possibly gcd(p−2,p+4)=gcd(p−2,6). Thus they have one shared divisor, 3, exactly when p≡2 mod 3. This is where the endpoint table outputs must agree mod 3 to have a common integer representative. Their agreement is sufficient by CRT. If probing the square diagonals and all four targets are locally squares, this remains the only compatibility condition: common residue zero forces both roots to be zero mod 3; common residue one lets either sign be chosen in each odd table.

More precisely, the number of root classes modulo the lcm is the product of the four local root counts, except that it is **halved** if the shared residue is 1 mod 3. Negation gives equal counts in the two root-sign classes in each of the two involved moduli. If the shared residue is zero, all pairs already agree; if the residues differ, none agree.

In the projective chart the first and last marks always collide in characteristic 3, since their difference is 6. In the table chart this collision matters for CRT only when their common coordinate is **zero** mod 3. For p≡1 they collide at a nonzero coordinate and there is no shared modulus. This separates geometric collision from arithmetic divisibility without treating either as independent data.

Example p=11: moduli 9,11,13,15, and target 1 on each has local root counts 2,2,2,4. The common register cuts their product 32 to 16 root classes modulo 6435. At p=7 the moduli 5,7,9,11 are coprime and the all-ones test has 16 root classes with no correction.

## 13/20 is a proper-divisor read, not the same 13 as in j

In Beal §4.2 (see the [paper](https://github.com/openai/math/blob/main/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf)), the overlapping dyadic slots u,2u,4u have orders 2,1,1. Isolate the upper cutoff L in [4,8]; the third slot is present for 1≤u<L/4. With dR=du/u² the exact pair contribution multiplying log 2 is
```
2·1·(1/2) ∫₁² dR + (2+1)(1/4) ∫₁^(L/4) dR
= 1/2 + (s(4)/4)(1−4/L),
```
where s(4)=σ(4)−4=1+2=3. At the actual L=5 this is 1/2+3/20=13/20. The first two orders are the proper divisors 1 and 2 of 4 *in reversed order*; their sum on the last slot cannot see that reversal. Their first overlap is also invariant because it sees the product 1·2.

That equivalence stops one slot later if we keep the paper’s pattern (initial order 2, all subsequent orders 1). At the slot 2^r u the pair coefficient with all earlier slots is (r+1)/2^r, versus the aliquot weight s(2^r)/2^r=1−2^(−r). They agree for r=1,2 and at r=3 they are 1/2 versus 7/8. An exact aliquot version at *any chosen top slot* is obtained by giving its earlier slots orders 1,2,4,… and the top slot one read; then the top interaction weight is literally the normalized proper-divisor sum. This is a counting dictionary for comparisons, not permission to use arbitrarily many independent Witt layers in the spectral proof.

## 36 and 1728: divisor ledger versus subgroup ledger

Arithmetic aliquot sums are s(36)=55 and s(1728)=3352. The scaled abundance read is more comparable:
```
σ(36)/36   = (7/4)(13/9)    = 91/36,
σ(1728)/1728 = (127/64)(40/27) = 635/216,
difference = 89/216.
```
Here 13 is the 3-primary divisor factor 1+3+9 before normalization; 89/216 comes from the two prime exponents changing from (2,2) to (6,3). It is not a count of covers or a spectral gain. Subtracting the self term 1 from both normalized sums leaves exactly the same difference for s(n)/n.

The [36-element monodromy](https://github.com/eliottcassidy2000/numerology/blob/4b549f71230fd4ae51077a0256a7e3fc62889bd8/papers/beal-2026-12-14-equation-number-ledger.md) is V⋊C₄, V=F₃², with a quarter-turn J, J²=−I. If one actually performs an “aliquot-like” census by **proper subgroup sizes** instead of arithmetic divisors, multiplicities matter:
```
size                 1  2  3  4  6  9 12 18 36
number of subgroups  1  9  4  9 12  1  0  1  1
```
To derive it, fix W=H∩V and the projection to C₄. A trivial projection gives the zero space, the four lines, and all of V. A projection C₂ allows each W (−I preserves them), with one lift for each coset in V/W. A full projection C₄ allows only W=0 or V (J has no invariant line), again with one lift for each coset, since I+J+J²+J³=0. The **sum of proper subgroup sizes with multiplicity is 166**, not the ordinary aliquot sum 55. In particular 12 is an arithmetic divisor of 36 but no subgroup has size 12; twelve sheets in Beal instead mean **index 12** with stabilizer size 3. This is the actual structural reason not to replace a marked monodromy by its divisors.

The four-offset comparison connects these readings, but preserves their types: cross ratio, integer divisibility, frequency window and subgroup index are different invariants.
