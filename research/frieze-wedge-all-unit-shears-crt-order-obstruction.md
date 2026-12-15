# Exact collision count for every unit shear of the signed multiplication wedge

Let N be odd, a be a unit modulo N, and [x] denote x up to negation. Write W(x,y) for the unordered multiset of [x] and [y]. Observe the same address before and after the determinant-one frieze shear S_a(x,y)=(x+ay,y). The address to recover is ordered, modulo simultaneous negation.

**Theorem.** Every report fiber is a singleton or doubleton. The exact number of doubletons is

    (gcd(N,a²+4) + gcd(N,a²−4) − gcd(N,a−2) − gcd(N,a+2)) / 4.

Thus a shear is lossless exactly when gcd(N,a²+4)=1 and at least one of a−2,a+2 is a unit modulo N. The prime-to-N shear 2 works everywhere; shear 1 fails only on the unique order-five packet when 5 divides N.

## Proof

Axes and equal folded coordinates do not collide because both 2 and a are units: on the diagonal the two possibilities have second reads involving [(1+a)x] and [(1−a)x], which coincide only when 2x=0 or 2ax=0. Off the diagonal and axes, there are four address candidates above the first report, two for each ordering. Same-order candidates cannot collide: [x+ay]=[x−ay] would imply 2x=0 or 2ay=0. A collision across orders requires the second read, as an unordered multiset, to equal the first; equivalently ay=±2x and ax=±2y. A pair of distinct folded classes then gives exactly one doubleton, and its endpoint classes are precisely [x] and [(a/2)x].

The two worlds are H_±=ker(a²∓4), with trivial intersection since gcd(N,8)=1. In either world, multiplication by a/2 on folded classes squares to the identity. Its fixed classes in H_+ come from (a−2)x=0 or (a+2)x=0, whose kernels intersect trivially. In H_− the only fixed class is zero. Count its nonfixed two-cycles using the odd group sizes, folding ±, and divide by two to count unordered pairs. This gives the formula. The losslessness condition follows because gcd(N,a²−4)=gcd(N,a−2)·gcd(N,a+2), and uv=u+v−1 precisely when u=1 or v=1. In particular the positive side is lossless exactly when either gcd(N,a−2)=1 or gcd(N,a+2)=1, even if different CRT components individually have no loss.

**Cross-component consequence.** A prime-power chart never has a positive-side doubleton. Two individually lossless charts can have a global doubleton: N=35 and a=12 reduce to +2 mod 5 and −2 mod 7. The two local reports know the opposite choices, but the globally folded read does not tell which component changed order relative to the other. The exact number of positive-side doubletons is (u−1)(v−1)/4, with u=gcd(N,a−2), v=gcd(N,a+2). The negative side contributes (gcd(N,a²+4)−1)/4. A single bit queried only when the doubleton flag is raised recovers the exact global ordered address up to common sign. For example choose the ordering by comparing the two least nonnegative folded representatives. This does not turn independently sign-folded CRT outputs into global residues for free.

## Comparison with prior work

- [Two sharp special shears and CRT sign gauges](https://github.com/eliottcassidy2000/math/blob/aa24d0f6f4d10f1f924cddc6bef2cbbd0360e297/research/modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md). The present formula treats all unit shears and distinguishes a pure cross-prime order obstruction from local order-four torsion.
- [Frieze unit test and the exact alternating prefix](https://github.com/eliottcassidy2000/abstract-structures/blob/1867fe68e605bc8544d8ece6da2017a12aba194f/abstract-concepts/modular-frieze-unit-read-and-exact-alternating-prefix.md). An input ownership bit is not a free auxiliary wire: a pair of inequivalent inputs cannot be reconstructed by computing a single-valued function of the report. A conditional mark preserves the original quantifier ownership; it neither computes a factorization nor separates PH levels.
- [Project 11 fixed-prime Hermite puncture translation](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md). Here too preserving the names of the pieces is different from testing them. The shear lemma supplies a finite descent test, not an absolute shtuka or a bound on the source height.

Exhaustive replay covered every unit shear of every odd modulus 3 through 109: 2,470 modulus–shear pairs. The proof does not require enumeration.
