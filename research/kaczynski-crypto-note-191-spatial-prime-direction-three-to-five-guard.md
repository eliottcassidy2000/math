# Three-to-five directional prime guards: sharp spatial convex-envelope extension of note 191

2026-12-23. Source reading: [crypto-notes 000191 matrix mortality undecidable](https://github.com/anthropics/crypto-notes/tree/main/notes/000191-matrix-mortality-undecidable). Read the mathematical intro, idea, carries, boundary, counter-machine/walker reduction and proof sections available in the TeX sources; no formal build rerun. The note's planar walk stores signed integer marks in a rational sum. Four primes inspect four linear directions, and a walk split into four commonly monotone phases leaves at most four leading points. The upper convex envelope has at most three ties, so one prime detects the nonzero sum. Separately the source uses alternating continued-fraction separators to prevent bogus carries and rank-one matrices to turn exact projective reach into matrix mortality (including the standard Collatz two-button example).

We extend ONLY the mathematical directional-separation lemma, with a sharp three-dimensional 3→5 transition and an explicit integral bit-height budget.

## Directional envelope lemma

Let V be a set of s distinct points in R^d. In dimension two consider directions h_t(y)=y_1+t y_2. There are at most s−1 real t for which the maximum of h_t over V is attained at two or more points (unless two points coincide, excluded). This is the source's upper-envelope argument.

In dimension THREE use moment-curve directions h_t(y)=y_1+t y_2+t² y_3. Then there are at most **2s−2** such real t. The bound is sharp, even for integer points and any prescribed ordered list of 2s−2 integer test slopes.

Proof. View the h_t(y) as distinct quadratic polynomials (allow linear or constant). First remove every polynomial globally dominated by another, meaning f(t)<=g(t) for all real t. If distinct quadratics are globally ordered, their equality occurs at at most one real point: the nonzero nonnegative difference is quadratic, with at most one real zero, or a positive constant. A dominated polynomial can therefore tie for the global maximum at at most one point, namely where it meets a chosen dominator. Removing all globally dominated polynomials does not alter the upper envelope (each is dominated by a maximal undominated polynomial, by finiteness). Let n be the number of undominated polynomials.

Among the n undominated polynomials, every equality that attains the envelope is a crossing: a tangency of distinct quadratics implies one globally dominates the other. Thus every tied maximum marks a switch of the winning label between adjacent open intervals (if several polynomials tie, the local winners on opposite sides are distinct; otherwise every other tied polynomial would be tangent to that winner). The compressed winner sequence has no consecutive repetition and cannot contain an alternating subsequence a,b,a,b of two distinct labels. Such an alternation forces at least three distinct zero crossings of their difference, impossible for a quadratic. A word with n labels, no consecutive equal labels and no alternating a,b,a,b has length at most 2n−1. Elementary induction: split at occurrences of its first label; each other label occurs in at most one of the internal blocks and the final block, since otherwise those occurrences with two first-label occurrences form an alternation. Each nonempty block has length <=2n_i−1 by induction, and at least r−1 such blocks are nonempty for r occurrences of the first label. Summing gives <=2n−1.

Hence at most 2n−2 tied slopes arise from undominated quadratics; at most s−n further slopes arise from removed ones. Total <=2s−2.

Sharpness: for prescribed slopes a_1<b_1<a_2<b_2<...<a_(s−1)<b_(s−1), take the zero polynomial and the s−1 quadratic humps −(t−a_i)(t−b_i). The upper envelope selects that hump inside its disjoint positive interval and zero outside, tying at every endpoint. All coefficient vectors are integral for integer endpoints. Thus 2s−2 probes can all tie, and 2s−1 arbitrary distinct probes always include a unique maximum. This is a sharp *unique-leading-direction certificate*, not a lower bound on every possible arithmetic noncancellation method.

In particular three monotone phase leaders need three probes in the plane, but FIVE in space (3→5 exactly). This is an exposed-support theorem, not a numerical association between three/five and the classification of Moore graphs.

## Marked prime comparison and finite height

Take a finitely supported signed integral tape f on Z³, with every nonzero coefficient of absolute value <=M. Suppose its nonzero support is a union of s chains, each with the same strict ordering under every selected direction h_j(y)=y_1+j y_2+j² y_3 (j=1,...,2s−1). The leading residual point in each chain is then independent of j. The maximum under any h_j is attained among these at-most-s leading points. Hence some chosen j has a unique leading point on the WHOLE support.

Choose distinct primes p_j>M and positive integer L. Define the single marked rational number
  E(f)=sum_y f(y) product_j p_j^(-L h_j(y)).
At the unique leading direction j, all nonzero f(y) are p_j-units, and the term of the leading point has strictly smallest p_j-adic valuation −L h_j(y). Therefore E(f)≠0. The same encoding separates two tapes whenever their signed difference coefficients are bounded by M and their difference support has the required chain decomposition. If each input has at most r such chains, use s=2r for differences, adjusting M for cancellation. No locally selected alternate point or coordinate frame is substituted. This is the source's planar prime valuation idea with the exact spatial guard count.

If all support positions satisfy max_i |y_i|<=H and there are N nonzero positions, one integral frame for the sum is the common denominator
  D=product_j p_j^(L H(1+j+j²)).
Then D E(f) is an integer, with absolute value at most N M D², because each term after multiplying by D has every prime exponent between 0 and 2 L H(1+j+j²). Thus bit lengths of the denominator and numerator are bounded respectively by
  1+L H sum_j(1+j+j²) log_2 p_j,
  1+log_2(N M)+2 L H sum_j(1+j+j²) log_2 p_j.
For fixed number of phases and fixed primes this is LINEAR in the marked coordinate height H, rather than the volume of the three-dimensional bounding box. All primes and coefficients refer to the same rational lift.

For more general ambient dimension d, the elementary pair-root bound gives (d−1) binom(s,2)+1 probes by taking polynomial moment directions of degree d−1; the sharp linear-in-s spatial bound above is substantially better than that naive quadratic count.

## Archive joins

- Prior Pythagorean ternary-tree / three-to-five planar-to-solid themes: two-dimensional support functions are lines, spatial moment support functions are quadratics; the upper envelope is exactly the mechanism that doubles the obstruction count minus one.
- The Collatz multiplication-table signed rail and Zsigmondy direction registers detect a unique unmatched local mark. Here one prime is GUARANTEED to see it when the path has finitely many monotone phases; it does not assert that every Collatz orbit enjoys such a phase bound.
- The earlier common marked integral lift and modular seam criterion (71979cfae8dfb733e40604eb2d29ac9436ccada0) are complemented by an explicit denominator and height bound for the SAME marked tape; an unbounded number of changes of direction remains a genuine condition that must be controlled.

This is a general geometry/valuation consequence of the public mathematical note. It makes no claim about undecidable finite automorphism-group towers or whether Collatz descends for every n; nor does it extend operational cryptanalytic attacks.
