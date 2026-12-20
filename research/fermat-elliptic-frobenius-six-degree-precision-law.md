# Six base degrees control all binary separation of elliptic extension traces

This completes the earlier [even trace calculation](https://github.com/eliottcassidy2000/math/blob/a04059fb89cb5428647c0115c6d77800ebaf9e12/research/fermat-elliptic-frobenius-dyadic-trace-separation.md), motivated by the root-free tournament charts of [Gauss](https://github.com/eliottcassidy2000/math/blob/fbb913b5ce134ed24904d864e46c1911c86c30ee/research/gauss-elliptic-two-triangle-counts-no-root.md) and [Riemann](https://github.com/eliottcassidy2000/abstract-structures/blob/aa3a6aee56b0bc48cb7ffb814ee255de5cad4764/abstract-concepts/elliptic-triangle-trace-root-free-cubic-extension.md). Riemann keeps the unsigned base trace as well as the signed cubic-extension trace. The example below shows why the latter alone is insufficient even when p>3 and the two base traces differ in absolute value.

## Exact law

Use D_0^(q)(X)=2, D_1^(q)(X)=X, D_(i+1)^(q)(X)=X D_i^(q)(X)−qD_(i−1)^(q)(X), for odd q. For an elliptic curve with Frobenius trace a over F_q, D_n^(q)(a) is its trace over F_(q^n). Set v=v₂ with v(0)=∞. Given a,b and n, peel off exactly one factor of 3 when present:

    (x,y,Q) = (a,b,q)                               if 3 does not divide n,
    (x,y,Q) = (a(a²−3q), b(b²−3q), q³)              otherwise.

Let k=v(n), D=v(x−y), S=v(x²−y²). Then the valuation of the nth trace gap is:

    k=0                                    D
    k≥1, opposite parities of x,y           0
    k≥1, both odd                          S+k−1
    k=1, both even                         S
    k≥2, both even                         S+v(x²+y²−4Q)+2(k−2).

In particular the separations visible at extension degrees 1,2,3,4,6,12, together with base parity, determine the separation at every degree. The last row is just the degree-four separation on the peeled chart plus two per further doubling. These are exact valuations, not estimates. Zero gaps are included.

## Proof

Write α+β=X and αβ=q; D_n^(q)(X)=αⁿ+βⁿ. Thus D_(mn)^(q)=D_m^(q^n) composed with D_n^(q), and D_2^(Q)(X)=X²−2Q. Peel the factor 3 if present, perform k successive doublings, then perform the remaining odd degree m.

The last step is a binary isometry on the compared pair. For even arguments, every odd-index polynomial is odd with odd linear coefficient: differentiate the recurrence at zero, using D_(2j)^(Q)(0)=2(−Q)^j. For odd arguments we only need odd m coprime to 3: if 3 was peeled off, both arguments became even, regardless of their original parities, and doubling keeps them even. At X=1 modulo 2 the pair (D_j,D'_j) has six-period table (0,0),(1,1),(1,0),(0,0),(1,0),(1,1), from the recurrence and its derivative. Therefore D'_m(1) is odd for m=1 or 5 mod 6. The difference quotient of any integral polynomial on a common residue class reduces mod 2 to that derivative, giving equality of valuations. For arguments of opposite parity (which only occur without peeling), D_m at 0 and 1 has distinct parities.

The first doubling gives gap (x−y)(x+y). If both arguments are odd, each further doubling multiplies the difference by a sum of valuation one: the two prior doubled terms are 1−2Q' mod 8 with the same odd parameter Q', so their sum is 2 mod 4. If both are even, the second doubling multiplies the gap by x²+y²−4Q. After that second doubling each term is 2 mod 8 (its prior value had valuation one and its parameter is Q²); their sum has valuation two. This residue and the valuation-two factors persist at later doublings. Opposite parities stay opposite. This proves all rows.

## A root-free collision at p=7, not explained by twist sign

The cubics x³+2 and x³+4 over F₇ have no roots, since the only nonzero cubes are ±1. Their curves have 9 and 3 points, giving traces −1 and +5. Both become trace 20 over F_(7³), hence they have identical point counts over F_(7^n) for **every** multiple of 3. At odd degrees coprime to 3 they are separated mod 4, and at even degrees n coprime to 3 their separation is 3+(v₂(n)−1) bits in valuation. Both cubics split over F_(7³); the coarse trace of that marked Paley chart collides even though the base absolute traces differ. The unordered three-root sets occupy charts whose eight-bin height data agree whenever the roots are labeled to make the triangle arrows agree: trace 20 fixes the triangle type by its mod-8 congruence, and the marked histogram inversion then applies. No claim is made about additional labels or rational rank.

Independently checked 495,000 cases with exact integer recurrence: q odd through 21, a,b each in [−12,12], n through 72.
