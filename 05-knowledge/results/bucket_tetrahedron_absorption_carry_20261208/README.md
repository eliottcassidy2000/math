# The bucket tetrahedron: absorption, cross terms, and carry

This extends the [natural-number bucket ledger](https://github.com/eliottcassidy2000/math/blob/327aa040298d46f2af00d07ccca3e4a0639de070/05-knowledge/results/metagraph_natural_number_bucket_ledger_20261208/README.md), the [four-card switch](https://github.com/eliottcassidy2000/math/blob/cb94f0a784a7ce918df79c7013d6828b58e34fc4/05-knowledge/results/four_card_forced_loss_lift_20261208/README.md), and the [older tetrahedron lens](https://github.com/eliottcassidy2000/math/commit/7197323a30d96e606ff98239089eb8e73c61f466).

## Four honest vertices

Use blue B, mirror O, straight twins P=T−X, and crossed twins X. Black total T is a reading of the last pair, not a fifth disjoint bucket. These are four slots rather than four freely positive counts: blue edges require two self-converse endpoints; crossed twins require two chiral endpoints; mirror loops require a merged loop. In particular B and X cannot both be positive in one endpoint row.

Choose the displayed vertex order (B,P,X,O) and point forward. Give the two crossing arcs (B,X), (P,O) independent switches u,v. This is a literal order-four tournament with Hamilton counts 1,3,3,5 in states 00,01,10,11. Reverse the displayed order and take the converse, and the switches swap. Matched settings are self-converse; mismatched settings are the chiral source/sink pair. This is converse symmetry, not automorphism group size: the chiral two have triangle rotations, while the self-converse two are rigid.

Changing only one chiral endpoint's sheet swaps P and X and fixes B and O. No such single transposition can be an automorphism of a tournament (it reverses the arc on the swapped pair) or an anti-automorphism (it fixes the arc between the two fixed vertices). Thus the displayed order or a second oriented frame is genuinely extra data, not inferable from four counts. The double exchange (B O)(P X) works as a change of frame with converse and gives the exact two-switch table, but it exchanges category labels; it is not the original sheet action. Merely pointing from high counts to low would always give a transitive tournament after ties were broken.

## A literal f, and the symmetry test

Read (A+B) f 1 f A f B left to right, with A,B positive. For f=max, the proposed identity holds exactly: Af1=A and A+B already dominates 1,A,B. That's an absorption law, not arithmetic carrying.

If instead f=lcm, both sides still make sense and the factor by which the right exceeds the left is exactly AB/gcd(A,B)². Write A=d a, B=d b with coprime a,b. Then a,b and a+b are pairwise coprime, and lcm(A+B,A,B)=d·a·b·(a+b). Equality is now equivalent to A=B. This distinguishes two meanings of asymmetry: at fixed sum 99, the skew pair (1,98) gives ratio 98, but the nearly equal coprime pair (49,50) gives 2450. Metric closeness and arithmetic overlap are different.

A separate, associative carry operation for the triangular arithmetic is
    (a,u) ⋆ (b,v) = (a+b,u+v+ab).
The mixed term is associative by ab+(a+b)c=bc+a(b+c). On the graph of u=binom(a,2) it stays on that graph. This is a concrete non-idempotent alternative to the absorption f.

## The exact Pythagorean face

Put a=A+1, b=B+1, so a+b=N. Count arcs of a tournament by an a|b vertex cut: binom(N,2)=binom(a,2)+binom(b,2)+ab. This is the user's triangular identity, independent of the arc directions. The same cut gives the actual Euclidean right triangle
    (b−a)²+(2√(ab))²=N².
At fixed N, cross mass ab is maximal at the most balanced cut, and minimal N−1 at (1,N−1). If a=b is disallowed the nearest unequal split is the maximum instead (for even N this loses one from the balanced maximum, when that split is available).

The triangle has integer sides iff ab is a square. Writing a=d u², b=d v² with u,v coprime gives the exact Euclid triple d(v²−u²,2uv,u²+v²). Conversely these are all the integer triangles from these cuts. Thus the square, product and sum operations meet directly in a Pythagorean chart, rather than just by naming three operations.

## An exact g: quotient and residue, not a fixed point

With m=AB>1 the literal integer equation AgB=m(AgB) forces AgB=0. Even modulo m the fixed-point equation forces zero. More generally modulo L the fixed-point set of multiplication by m has size gcd(m−1,L): this ranges from all residues (m≡1 mod L) to just zero (coprime case). It is not the same equation as taking a remainder.

The nondegenerate operation is instead the unique lift x=r+mk, 0≤r<m. A fixed r leaves an unbounded quotient k; two residues can be equal with arbitrarily different lifts. For a product of two lifted numbers,
    (r+mk)(s+ml) = rs + m(rl) + m(ks) + m²kl.
These are four corners of an outer product, with diagonal product equal to off-diagonal product. Operand exchange fixes the two same-place terms and swaps the mixed pair. At identical operands the middle terms coincide, giving three values with the middle one counted twice. At maximal skew (one operand in the first residue block, the other in an arbitrarily high block), the low residues cannot recover the mixed contribution. To carry the product, the new residue is rs mod m and the quotient is floor(rs/m)+rl+ks+mkl. Addition has the corresponding quotient k+l+floor((r+s)/m). Together these are a lossless computational replacement for the proposed loop of operations, not a new algebraic definition of exponentiation. The two switches of the four-card board can, for example, mark whether each operand is below or above its first carry boundary m.

## What the Riemann sphere loses

In homogeneous coordinates for the [projective line](https://dermenjian.com/teaching/unimanchester/course/20222/files/notes/MATH20222_notes_student_10.pdf#page=8), addition gives [ad+bc:bd] and multiplication [ac:bd] from [a:b],[c:d]. The indeterminacy is an actual [0:0], not an extra number. For example t and −t+c both tend to infinity on the sphere but their sum tends to any chosen c; 1/t and c t approach 0 and infinity for nonzero c but their product is c. The missing data is a relative rate or finite offset. This is analogous to losing a quotient or a sheet mark, not an equivalence between those objects.

Run `node replay.js` for the four physical switches, f laws, residue carries, and fixed-point checks.
