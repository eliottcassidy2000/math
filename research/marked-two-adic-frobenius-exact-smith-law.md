# Exact Smith law in a marked 2-adic Frobenius frame

## Statement

Fix integers 1 ≤ s ≤ r, an odd 2-adic determinant p with t=v₂(p−1)≥s, and a named copy of C_(2^r) × C_(2^s) in (Q₂/Z₂)². Choose the basis sending its generators to 2^(-r)e₁ and 2^(-s)e₂. Draw a uniformly from 1+2^r Z₂, c uniformly from 2^r Z₂ and b uniformly from 2^s Z₂, independently, and put d=(p+bc)/a. This is the uniform compatible fixed-determinant matrix law at every precision ≥r, not an assumption about the Galois image of a particular elliptic curve.

If the Smith exponents of F−I are e≤f, then for k≥0
$
  {Pr}(e\ge k)=\mathbf 1_{k\le t}\,2^{-(k-s)_+-2(k-r)_+}.
$
Null exceptional determinants have measure zero. For every k of positive mass, conditional on e=k the other exponent f satisfies:
* k<r: f≥r, and Pr(f≥r+j)=2^(−j), j≥0.
* k≥r: Pr(f≥k)=1, and Pr(f≥k+j)=u·2^(−(j−1)), j≥1, where u=3/4 if k=t and u=3/7 if k<t.

These are exact dyadic probabilities after multiplying by Pr(e=k); the conditional denominator 7 comes from excluding the zero mod-2 matrix. With all precision n rows present, each tail e=k, f≥j is exact for j≤n. No exponentially large matrix census is needed to evaluate it.

## Proof

For e≥k, a−1,c,b must have valuation ≥k. In these coordinates d−1 has valuation ≥k exactly when p−1 does. The first formula follows by independent uniform congruence counts.

Write a=1+2^r x, c=2^r z, and use
$
 a\det(I-F)=(a-1)(p-a)-bc .
$
If e=k<r, then either v₂(b)=k or t=k and b is divisible by 2^k. In the former case division by 2^(r+k) gives a unit coefficient of z, hence a uniform value given a,b. In the latter case if v₂(b)>k (including b=0), the x-part is x(h−2^(r−k)x), h=(p−1)/2^k odd. This polynomial preserves uniform measure: the difference between its values at x and x' is (x−x') times an odd number, so it permutes each dyadic ring. Division by the unit a does not change the valuation. Subtract e=k from the determinant valuation to get the stated geometric tail beginning at r.

If e=k≥r, condition first on e≥k and write a=1+2^k x, b=2^k y, c=2^k z. The residues x,y,z are independent uniform. The bottom diagonal of (F−I)/2^k is h−x modulo 2, h=(p−1)/2^k. If h is odd the reduction has trace one, so e=k is automatic. Exactly 2 of its 8 matrices have odd determinant. For h even the zero triple is excluded by e=k, and 4 of the 7 remaining matrices have odd determinant. In a surviving singular residue class, the numerator after division by 2^(2k) is x(h−x)−yz. If h is odd, varying x within its parity class maps bijectively to the values of a fixed parity by the same difference argument. If h is even, at least one of y,z is odd: otherwise singularity would force x even, giving the excluded zero. Vary the other coordinate within its parity class. In either case, the next bits are independent fair bits in the sense of the exact tail. The two conditional masses and claimed f tails follow. For the finite assertion, changing entries of F by multiples of 2^n changes det(F−I) by a multiple of 2^(n+k) when e=k<n.

## Actual marked curve

Take the first Connell–Dujella curve on [Dujella's C₂ × C₈ table](https://web.math.pmf.unizg.hr/~duje/tors/z2z8.html), given by y²+xy=x³+Ax+B with A=−15745932530829089880 and B=24028219957095969426339278400. For each odd good prime, the marked 2-primary subgroup injects under reduction. The 2-primary group is the kernel of F−I on (Q₂/Z₂)², so the two Smith exponents are its elementary divisor exponents. [The exact replay](https://github.com/eliottcassidy2000/math/blob/0b68f32dadc3cff3cf5b58d0f37f27faff264c39/research/marked-two-adic-frobenius-exact-smith-law.js) counts points and multiplies out the odd-order part of each point in the monic model once the total order is known.

| p | #E(F_p) | 2-primary invariants |
|--:|--:|:--|
| 73 | 64 | C₈ × C₈ |
| 89 | 96 | C₂ × C₁₆ |
| 97 | 96 | C₄ × C₈ |
| 113 | 128 | C₄ × C₃₂ |
| 257 | 256 | C₁₆ × C₁₆ |

Thus even within p≡1 mod 8 on one marked curve, the same point count (96 at 89 and 97) admits different integral answers. For p≡3 mod 4 on any such good reduction, e=1 exactly, so the point count itself determines the whole 2-primary group. For p≡5 mod 8 the extra selector is whether b≡0 mod 4. This is precisely one additional bit, and the marked maximal model shows when that bit has two genuine outcomes. For a single actual curve, an all-order prime-density conclusion would need its actual 2-adic image. The next section proves the first arithmetic stratum, modulo 8. The point-count alias is not an alias of the full good-prime Euler factors, which include p.

## Actual mod-8 image and a prime-density theorem

The same single computation at 89 **certifies the full marked mod-8 Galois image** for this curve. In the basis above the marked stabilizer consists of the 16 matrices [[1,b],[0,d]], with b even and d odd mod 8. Its determinant kernel has order 4 and consists of translations by b in 2Z/8Z. Frobenius at 89 has determinant 1 mod 8, and its computed first Smith exponent is one. Since a−1 and c vanish mod 8 and d−1 also vanishes mod 8 here, this forces b≡2 mod 4. Its single translation therefore generates the entire determinant kernel. The Weil pairing makes the mod-8 determinant the cyclotomic character, which is onto over Q. An image containing the kernel and surjecting on the determinant equals the marked stabilizer.

By finite Chebotarev, conditional on a fixed good-prime residue p mod 8, the four possible values of b give equal mass for class-invariant predicates, though b itself is a basis coordinate and need not be a class invariant. Reading off the first Smith exponent gives:

| p mod 8 | e=1 | e=2 | e≥3 |
|:--|--:|--:|--:|
| 3 or 7 | 1 | 0 | 0 |
| 5 | 1/2 | 1/2 | 0 |
| 1 | 1/2 | 1/4 | 1/4 |

For the last row, the 89 witness certifies more than one example of a hidden integral direction: half of the p≡1 mod 8 primes have first exponent one, and precisely one quarter fix all of E[8]. These are natural densities among the stated prime classes with finitely many bad primes removed. Nothing here asserts maximality at levels beyond 8, so the model's full higher dyadic law does not yet follow for actual primes.

## Method transfers, not analogies by integer alone

* The atlas's [marked-read framework](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) asks which projection forgets a required answer. Here the determinant is the forgotten-coordinate projection: the first Smith exponent restores the whole two-factor group description.
* The older [confluent Hasse observer](https://github.com/eliottcassidy2000/math/blob/087161d74a0471d280602350d45eb3262255c593/04-computation/confluent_consecutive_hasse_observer_thm4010_independent_audit.py) keeps gcd data alongside the determinant. The same separation appears here, where the gcd is the first layer of the marked law.
* The [negative Collatz joint carry](https://github.com/eliottcassidy2000/math/blob/087161d74a0471d280602350d45eb3262255c593/05-knowledge/results/collatz_mod6_20260921_g_negatives_joint_carry.md) retains a lift coordinate separately from a residue. Here the odd derivative gives the exact rule to renew that coordinate on every higher digit.
* The [degree-to-book dictionary](https://github.com/eliottcassidy2000/math/blob/087161d74a0471d280602350d45eb3262255c593/05-knowledge/results/cauchy_erdos1033_600_triangle_degree_book_dictionary_20261212.md) subtracts the overlap rather than inferring it from marginals. Here the zero triple must explicitly be removed before normalizing the trace-zero branch.
* The useful algorithmic transfer from [Aggarwal–Morolia](https://hexagonmath.org/2612.01866v1) is to resolve a joint obstruction before enumerating, not to invoke their integer-programming theorem here. The [Big O Speedrun](https://bigospeedrun.com/) framing suggests comparing against enumeration at fixed precision: for one determinant and n≥r, the candidate space has size 2^(3n−2r−s), but the closed law gives a point probability by a constant number of valuation, exponent and integer operations in symbolic dyadic form. Writing dense numerators or denominators costs their output bit length.

## Replay and scope

Run with Node: `node marked-two-adic-frobenius-exact-smith-law.js`. It checks 1,559,733 matrices over dyadic rings of levels 3–6 and 1,534 nontrivial tail comparisons, then computes all the cited point-count/group examples. This is an exact marked good-reduction model and a local comparison test, not a shtuka over Spec(Z), a global height inequality, or a distribution theorem for the chosen curve.
