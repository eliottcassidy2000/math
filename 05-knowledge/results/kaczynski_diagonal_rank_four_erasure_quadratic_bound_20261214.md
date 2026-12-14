# Sharp pairwise erasure limit for rank-four universal diagonal marks

[Euler's joint-eigenspace gcd criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/cd13fe5576ab6822137e603e3ca338f703f1c807) says when a fixed bank of diagonal shifts repairs every irreducible dyadic anchor, without knowing the anchor first. It also makes an exact noisy-design question possible: how large can the bank be if **any two surviving marks** must suffice, even when the lost marks are adversarially erased? The rank-four answer is governed by a quadratic form, not just by the sizes of the joint cells.

**Theorem.** Let \(g=4k\ge8\), and let every mark be a binary diagonal projection with exactly four marked coordinates. A family in which every pair universally removes the dyadic top-bit ambiguity has at most \(g-3\) marks. This is attained by fixing three common coordinates and using each of the other sites for the fourth. The same maximum holds for marks of rank \(g-4\), by complementation. In particular on eight coordinates the maximum is five. With \(t\) arbitrary mark erasures and \(t+2\) total rank-four marks, universal repair is possible exactly for \(0\le t\le g-5\). This statement prices the minimum possible survivor count, not banks that plan to retain three or more marks.

## Turn physical mark pairs into binary inner products

For two four-subsets \(S,T\), put \(c=|S\cap T|\). Their four joint membership cells, including any empty ones (zero does not affect the gcd), have sizes \(c,4-c,4-c,g-8+c\). Their gcd is \(\gcd(4,c)\), so the pair works universally iff \(c\) is odd. The same holds after complementing all marks. Thus write the incidence vectors as \(v_i\in\mathbb F_2^g\), each of weight four, with \(v_i\cdot v_j=1\) for distinct marks. The displayed common-three construction has this property.

## Why the two ranks allowed by linear algebra both fail

Let \(E\) be the binary even-weight space. Its dot form is alternating, with radical spanned by the all-ones vector \(\mathbf1\), and the quotient \(W=E/\langle\mathbf1\rangle\) has dimension \(g-2\). It carries the quadratic form
\[
Q(v)=\mathrm{wt}(v)/2\bmod2,\qquad Q(v+w)=Q(v)+Q(w)+v\cdot w .
\]
The form descends since \(g\) is a multiple of four. Every projected mark has \(Q(v_i)=0\). Their Gram matrix is \(J_m+I_m\), of rank \(m\) for \(m\) even and \(m-1\) for \(m\) odd. Thus \(m\le g-1\).

If \(m=g-1\), their images span \(W\), and their sum is orthogonal to all of \(W\), hence zero there. But \(Q(\sum_i v_i)=\binom{m}{2}\bmod2=1\), since \(m\equiv3\bmod4\). Impossible.

If \(m=g-2\), the projected marks give a basis. Its form on a coefficient vector of weight \(w\) is \(\binom w2\bmod2\), so its quadratic Gauss sum is
\[
\sum_{w=0}^{g-2}\binom{g-2}{w}(-1)^{\binom w2}
=\operatorname{Re}\bigl((1-i)(1+i)^{g-2}\bigr)
=(-1)^{k+1}2^{g/2-1}.
\]
On the physical side the same sum over \(W\) is one half of the sum over \(E\), namely
\[
\tfrac12\operatorname{Re}(1+i)^g=(-1)^k2^{g/2-1}.
\]
The signs differ, so such a basis cannot exist. This proves \(m\le g-3\) and sharpness. More generally the same upper bound applies to any allowed mark weight divisible by four in ambient rank divisible by four: universal pairs must intersect oddly (all cell sizes otherwise even), and their quadratic values still vanish. The common-three construction is specific to weight four and its complement.

The same model explains why this is not the ordinary paired-edge sphere bound: the adversary here erases *whole diagonal mark charts*, and survival must mean the remaining charts eliminate the stabilizer for every anchor. A useful next test is the regime of three surviving rank-four marks. There pairwise odd intersection is sufficient but not necessary: if all pair intersections are even and the triple intersection is odd, a triple does repair (one odd joint cell suffices to defeat the only prime divisor of the putative common gcd, which divides four). For instance three coordinate hyperplanes of the form \(x_i=1\) in the affine cube \(\mathbb F_2^3\) have sizes four, pair overlaps two, and one triple point. This gives a concrete obstruction to treating that regime as purely pairwise.

**Archive draws.** The [ternary Witt carry replay](https://github.com/eliottcassidy2000/math/commit/518f8afb28069f3ecffbf4419556391aa6acd75d) separates a subfield compatibility check from the arithmetic of the whole carry. The [simplicial carry-family criterion](https://github.com/eliottcassidy2000/math/commit/bc93ed6d8204a2a305c9dc163c0c6fd040748a60) shows how jointly prescribed fibers acquire closure constraints. The [Golomb/graceful labeling boundary](https://github.com/eliottcassidy2000/math/commit/a33c5f4ca9287b8e3458fa6a2bdfa52f098b9889) distinguishes universal pair separation from a problem needing only an actual graph of pairs. Here the universal two-survivor requirement is literal; keeping three survivors can make pairwise separation unnecessary.


## Three survivors on eight coordinates: exact maximum 20, via the Klein quadric

There is also a sharp answer for the first genuinely three-way case: on eight coordinates the largest bank of distinct rank-four diagonal marks such that **every three** repair every irreducible anchor has **20 marks**. In particular, with 17 whole-chart erasures, 20 fixed marks are enough. This is not a graph clique count: the obstruction after passage to the physical complement classes is a projective pencil.

A rank-four support, modulo switching it with its complement, is precisely a nonzero isotropic point of the six-dimensional plus-type space \(W\) above. To see the plus-type model concretely, index the eight coordinates by \(\mathbb F_2^3\). The support of every nonzero linear function has four sites, and the functions give a three-dimensional totally isotropic subspace modulo constants. Extend its basis to a hyperbolic basis: choose polar dual vectors, add a suitable triangular matrix of the isotropic basis vectors to kill mutual pairings, then add the individual dual's matching isotropic basis vector to kill its quadratic value as needed. In these coordinates \(W\) identifies with \(\Lambda^2\mathbb F_2^4\) with the Pfaffian quadratic form
\[
Q(x)=x_{12}x_{34}+x_{13}x_{24}+x_{14}x_{23}.
\]
Its nonzero singular bivectors are exactly the decomposable bivectors, hence the 35 lines of \(\mathrm{PG}(3,2)\). This follows also by reducing the associated alternating four-by-four matrix to rank-two and rank-four normal forms: the Pfaffian vanishes exactly in rank at most two. Two such lines intersect iff the corresponding polar product (their wedge) is zero. A totally isotropic projective line of the quadric consists of three bivectors sharing the same vector factor; equivalently it is a full pencil of lines through one point in one plane of \(\mathrm{PG}(3,2)\).

**What is a bad triple?** If a pair has odd intersection it already repairs. Otherwise all pair intersections and individual sizes are even. Möbius inversion of the membership counts modulo two implies that all eight cell sizes have the parity of the triple intersection. Thus failure means every nonempty cell is even. With eight physical sites there are then at most four nonempty cells. Such a bad triple has projectively dependent classes: for at most three cells their quotient by constants has dimension at most two, and with four cells they each have size two. In the latter case the three rank-four indicator vectors use two cells each, so lie in the even space on the four cells; modulo constants that space also has dimension two. Conversely if three distinct complement classes are dependent, their sum being zero or the all-ones vector imposes a fixed parity of membership words, so at least one of the eight cells is empty. In this situation the distinct isotropic classes are also pairwise orthogonal (use the quadratic form on their sum), hence all cells are even. Therefore the exact bad triple of *distinct* classes corresponds to a full projective pencil.

**Upper bound and attainment.** For one representative per class, look at the selected lines through any fixed point \(P\) of \(\mathrm{PG}(3,2)\). In its quotient Fano plane, those directions contain no full line. A Fano cap has size at most four: if it contains one point, the other six are paired by the three lines through it, with at most one chosen per pair. There are 15 points \(P\); each selected line contains three, so the total is at most \(15\cdot4/3=20\). This bound still holds if one allows both physical complementary marks in the same class. A doubled class cannot coexist with any other selected line meeting it, since those three physical marks would have all even joint cells. Doubled lines must therefore be pairwise skew. At each of their three points the total line multiplicity is exactly two instead of at most four; elsewhere the cap bound still applies. If there are \(d\) doubled lines the total number of physical marks is at most \(20-2d\).

To attain 20, choose any nondegenerate alternating form on \(\mathbb F_2^4\), and take every projective line that is **not** totally isotropic for that form. Through \(P\), the three totally isotropic lines through \(P\) form exactly one line of its quotient Fano plane (the directions in \(P^\perp/P\)). The other four form a cap: a distinct Fano line must meet the removed line. Thus the 20 chosen lines contain no full pencil. Choose either physical support in each complement class. This achieves the bound, and shows that allowing a third surviving chart can buy much more resilience than trying to make every pair pass.
