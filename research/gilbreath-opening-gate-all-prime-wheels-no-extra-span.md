# Moduli above 5 add no further span cost to the alternating opening gate

The [mod-three span result](https://github.com/eliottcassidy2000/math/blob/284a7c303778ea0b1db7eef89de74feb7ffd3f81/research/ramanujan-gilbreath-prime-opening-gate-mod-three-span-premium.md) gives sharp leading constant 5/4 for the alternating, strictly growing gap-change gate on odd integer tapes avoiding 3. The [depth-four opening analysis](https://github.com/eliottcassidy2000/math/blob/2565d5b1c636f7c8f1e07dbabb75aa1497d0e48b/research/gilbreath-depth-four-dyadic-opening-sharp-span-and-prime-wheel.md) sees a mod-five exclusion at exact equality. A complementary construction shows **no finite prime wheel raises the leading constant**, with an O(N) error independent of the wheel. In three of the five starting gap classes it gives an exactly span-minimal tape admissible at every prime.

## Pair quadratics at the cheapest equality profile

Let N be the number of gaps, q=floor(N/2), and L=ceil(N/2). Start with low-first half-gaps
     
    low_j = L−j,   high_j = L+1+2j,   j=0,…,q−1,
     
and append low_q if N is odd. They are positive. The changes of the half-gaps have magnitudes 1,2,4,5,7,8,… and alternate in sign, so this opens the required gate. The full gaps are doubled. Their exact span is N(N+1)+q(q−1), twice the depth-four integer minimum cited above.

Write P for the starting site and B=4L+1. The pair boundaries and midpoints (before and after the low gap) are
     
    P_j = j²+Bj+P,
    Q_j = j²+(B−2)j+P+2L.
     
Writing D=B²−4P for the first discriminant, the second is D−24L. The final boundary or midpoint, according to the parity of N, uses the same formulas.

For any odd prime p, both polynomials avoid zero at **all** indices j mod p if and only if D and D−24L are both quadratic nonresidues. Since 4 is invertible, this is an exact test of the admissible P classes. If d=24L≡0 mod p, there are (p−1)/2 possibilities. Otherwise there are exactly

    (p−3 + χ(d) + χ(−d))/4,

where χ is the quadratic character. To see this, expand (1−χ(x))(1−χ(x−d))/4 over x≠0,d. The linear sums each omit a single nonzero character, and the full quadratic correlation is −1. For completeness, the latter follows by counting y²=x(x−d): after completing the square it is a difference of two squares equal to d², with p−1 choices of the first nonzero factor and its forced partner.

For p=3 the difference is identically zero. At p=5 the count is positive exactly for L≡0,1,4 mod 5. For **every** p≥7 the count is positive for **every** L. Hence whenever L lies in one of the allowed mod-five classes, the exact equality profile is prime-tuple admissible at every prime. At 2 choose P odd. If L is in one of the other two classes, increase L to the next allowed integer (at most 2 larger); this simply increases all full gaps by at most 4 and retains the opening signs. The span is still 5N²/4+O(N), with the implicit constant independent of the wheel. For each finite wheel, CRT chooses P simultaneously for its primes; the cost of the wheel is paid in the *starting height* or density of origins, not in the span of this construction.

## Consecutivity remains arithmetic, not a wheel consequence

These are unconditional tests and constructions of odd integer tapes, not asserted prime runs. There is a conditional prime consequence at each fixed N: for every unmarked even offset inside the span choose a different prime larger than the span, and impose a residue of P making that hole divisible by its assigned prime. At a guarded prime none of the marked offsets coincide with its hole modulo the prime. The endpoint forms in the resulting progression are still admissible: at guard primes that follows by construction, and at other primes by the admissibility just proved and invertibility of the progression modulus. Dickson's prime-tuples conjecture would give infinitely many placements with the marked endpoints prime and all interior holes composite. No unconditional inference of occurrence is made.

The [mod-15 phase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/mod15-height-cycle-finite-horizon-entropy.md) retains the needed residue, the [two-track seam wheel](https://github.com/eliottcassidy2000/math/blob/152f9363421c804ec39589adece076fa5edee763/research/gilbreath-adjacent-krawtchouk-charts-seam-and-sharp-prime-wheel.md) separates finite admissibility from occurrence, and the [large-guard ranking law](https://github.com/eliottcassidy2000/math/blob/22fdaa6ec3fe6c24c19468b1cd41d6430943a1e5/research/gilbreath-stride-eight-crt-large-guard-coverage-and-ranking-return.md) distinguishes marked-prime conditions from coverage of holes. This exact two-quadratic mechanism has no implication for the fixed prime-2 wall.

[Gauss's parallel all-wheel construction](https://github.com/eliottcassidy2000/math/blob/82557bb45f6c483fb0c631f821e0e75718240496/research/gilbreath-dyadic-opening-gate-fully-admissible-sharp-span.md) independently reaches the 5/4 leading constant by making the two discriminants agree at both 3 and 5. The exact nonresidue correlation above also retains the nonzero square differences at 5, which is why an adjustment of at most two in L suffices and three mod-five classes need no adjustment at all.
