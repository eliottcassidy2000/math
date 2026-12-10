# The Paley octahedron is a Hecke trace, with a modulo-64 orbit correction

Let q=p^e≡3 mod 4. For the Paley skew conference matrix, the [octahedron reduction](PALEY-OCTAHEDRON-LEGENDRE-MOMENT.md) and the existing twisted Legendre-moment evaluation give the exact formula

    O(K) = −q(q²−1) t_q,

where t_(p^e)=α_p^e+β_p^e, and α_p,β_p are the roots of X²−a(p)X+p³ for the weight-four level-eight newform η(2z)^4η(4z)^4. This simply substitutes [Hung Dang, Theorem 3.9](https://arxiv.org/html/2611.27775v1#S3.SS6) into the octahedron formula; the prime-field trace identity is due to Ahlgren and Ono. At prime powers t_q is a Frobenius trace, **not** the Fourier coefficient a(q).

Here are two further consequences for the graph invariant. They do not determine the full Hadamard permanent.

## A projective involution gives the sixth binary digit

Put R(q)=q³−12q²+56q−91. By [Dang’s Corollary 1.2(a) and the projective orbit normalization](https://arxiv.org/html/2611.27775v1#S1), the weighted count of ordered triples of disjoint two-point rational sets, with all three pairwise resultants square, is (R(q)−t_q)/64. Each orbit contributes the reciprocal of its stabilizer order. This condition is the all-split Richelot stratum; the resultant square classes can equivalently be tested by multiplying the four projective determinants between two pairs. The following exact stabilizer count determines its fractional part.

A stabilizer injects into the three pair-permutation bits, since an element fixing all six points is the identity. Therefore any nontrivial stabilizer element is an involution. If it is split, put it in the form x↦−x. Any invariant pair is its fixed pair {0,∞} or a 2-cycle {a,−a}. Two 2-cycles have square resultant, being a square of a difference of squares; the fixed pair and a 2-cycle have resultant class −a², nonsquare. Thus in a qualifying triple a split involution must swap all three pairs.

A nonsplit involution is conjugate to x↦d/x with d nonsquare: first send any rational 2-cycle to {0,∞}. Its finite 2-cycles have constant term d. Writing their two quadratics as x²−s_A x+d and x²−s_B x+d shows their resultant is d(s_A−s_B)²; the pair {0,∞} has the same nonsquare cross class d against any finite 2-cycle. No qualifying triple is fixed by such an involution. Consequently every nontrivial stabilizer has order two: two different elements each swapping all three pairs would have product fixing all six points.

There are q(q+1)/2 split involutions, one for each unordered rational fixed pair. For each, with m=(q−1)/2, there are m(m−1)(m−2) ordered triples of its 2-cycles. Each orbit with a nontrivial stabilizer has size q(q²−1)/2, and the stabilizing involution is unique. Therefore the number of half-weight orbits is exactly binom(m−1,2), and

    t_q ≡ R(q) − 32 binom((q−3)/2,2) mod 64.

Equivalently the twisted elliptic moment M(q)=−t_q−q−1 is 32 modulo 64 for q≡7 or 11 modulo 16, and is 0 for q≡3 or 15. This gives the formerly undetermined bit in the earlier modulo-32 calculation. For q=3 the direct moment is zero. For q=7,11,19,23,47 an independent enumeration of projective pair triples gives respectively 168, 9240, 369360, 1341912, 128630352 ordered qualifying triples, matching the weighted counts after dividing by q(q²−1).

## The normalized ternary octahedron has an exact eventual digit cycle

For p=3, a(3)=−4 and the roots of X²+4X+27 have 3-adic valuations 0 and 3. Write α for the unit root; then α≡−4 mod 27 and β=27/α. For odd e, q=3^e and

    O(K)/q = (1−3^(2e))(α^e+β^e).

In particular O(K)/q≡(−4)^e mod 27 for every odd e≥3. More sharply,

    v₃(O(K)/q+1)=1+v₃(e).

Indeed v₃(α+1)=v₃(α²−1)=1, so for odd e the usual lifting of powers of 1+3u gives v₃(α^e+1)=1+v₃(e). The β^e and 3^(2e) corrections have strictly larger valuation. Also α has order 2·3^(r−1) modulo 3^r. Once 2e≥r the normalized octahedron is exactly α^e mod 3^r, and as e ranges over odd values past that cutoff it runs once through each unit residue congruent to −1 mod 3 in a full cycle of length 3^(r−1) in the odd-exponent index. This is an exact clock in the first varying coefficient, not a statement about the entire permanent.

A few checks: t₃=−4, t₂₇=260 and t₂₄₃=−6964 by the two-term recurrence t_(3^e)=−4t_(3^(e−1))−27t_(3^(e−2)), starting at t₁=2. These agree with the prior direct finite-field moments. The seminar's [finite-depth distinction between indistinguishable and readable layers](https://app.slack.com/archives/C0CR5PHT4LR/p1796898808105879) suggested replacing the old modulo-32 statement by an exact stabilizer count and separating a normalized invariant from the full permanent.
