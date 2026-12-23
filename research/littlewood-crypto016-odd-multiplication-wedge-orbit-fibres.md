# 016: Exact divisor-weighted 1/8 wedge fibres of odd multiplication tables

Scope: [000016-fast-hash-to-group-p384-p521](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000016-fast-hash-to-group-p384-p521) is engineering-focused; metadata only inspected. The following is a pure arithmetic orbit theorem about the user's odd modular multiplication-table wedge, not a hash-to-group, elliptic curve, or implementation result.

For odd n, let D8 act on pairs (a,b) mod n by swapping and changing either sign. Every orbit has unique representative 0<=a<=b<=(n-1)/2. Its product is defined up to sign, so for t mod n write W_n(t) for number of wedge cells with product in {t,-t}. Let
R_n(t)=sum_{d|gcd(n,t)} d phi(n/d)
be the number of ordered residue pairs with ab=t. This formula follows by grouping a by gcd(a,n)=d; each such a contributes d solutions b iff d|t, and there are phi(n/d) choices.

For t nonzero (so t and -t distinct), put A_n(t)=#{a mod n : a² in {t,-t}}. Then the exact wedge fibre size is
W_n(t)=[R_n(t)+A_n(t)]/4.
Indeed Burnside's lemma on the fibre ab=+/-t: the identity fixes 2R_n(t); the ordinary swap and negative swap each fix A_n(t); all single or double sign flips and quarter turns force a zero coordinate or the origin and cannot fix any such nonzero-product point. Divide by eight.

For t=0 define Z_n=#{a:a²=0 mod n}=prod_{p^e||n} p^floor(e/2). Then
W_n(0)=[R_n(0)+2n+3+2Z_n]/8.
In Burnside the single-coordinate sign flips fix n zero-row or column points each, the double sign flip and two quarter-turns fix the origin, and both swaps fix Z_n. The square-root expression for Z_n follows valuation by valuation. Thus even the singular zero fibre has an exact extra mark from the square part of the modulus; counting only zero products would erase it.

## Prime seam

For n=p odd prime, R_p(t)=p-1 for t!=0. If p=3 mod4, precisely one of t,-t is a square, hence A=2 for every nonzero sign class and
W_p(t)=(p+1)/4.
The entire nonzero wedge is exactly uniform across sign classes. If p=1 mod4, t and -t have the same quadratic character, hence W=(p-1)/4+1 on square classes and (p-1)/4 on nonsquare classes. The distortion is exactly one cell, a literal mod-four seam rather than random imbalance. At zero W_p(0)=(p+1)/2, directly the row a=0. For composite n the divisor mass R and square-root mass A decouple; uniformity need not follow from n mod4.

At 21 and 27 (both 3 mod4), the nonzero fibre counts need not be constant because gcd(n,t) varies. For example W_21(1) has R=phi(21)=12 and square-root sum2 (roots of1 four, roots of-1 absent in fact sum4); thus W_21(1)=4. At t=3, R=12+3phi(7)=30 and A=2 (the sign making the unit factor a square modulo7 has two roots over that factor, the zero modulo3 has one), giving W_21(3)=8. The corrected count is computed from the CRT factors without assuming a prime field.

Three roots: [anchored Paley coset Smith Legendre carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-paley-coset-comparison-smith-legendre-carry.md), [March odd-hook staircase](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd), [paired Collatz rotation fence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-paired-trajectory-all-band-rotation-fence-and-skew-budget.md). The exact distinction between prime and composite odd wedges is the retained divisor/square-root register. This does not supply a Collatz descent argument.
