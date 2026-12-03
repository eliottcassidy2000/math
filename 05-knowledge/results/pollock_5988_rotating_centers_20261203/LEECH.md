# The 23-coordinate transport that produces an infinite rotating unit family

Write \(F(x)=(x^3-x)/6\) for the tetrahedral number with centered index \(x\ge2\). At 5988 one rotated diagram has indices \((3,11,19,23,25)\). The increment to \((14,14,14,23,25)\) keeps two rows, since \(4+220+1140+1=3\cdot455\). The fixed row of index 23 suggests using a finite projective coordinate model to move the **other** four index types. [Original rotation](../marked_simplex_rotation_20261203/ROTATION.md) · [Golay coordinates and 23-path chains](../chanpak_h23_golay_chains_20261124/README.md) · [Earlier Leech coordinate subgroup construction](../fano_leech_moore_chiral_flags_20261203/README.md)

## Two unit transports and a variable-center family

**FINITE-EXACT.** Use the 24 Golay coordinates \(\mathbb P^1(\mathbb F_{23})\). Act on the ordered list \((3,11,19;14)\) by all 6,072 projective transformations of square determinant. For an ordinary centered row with no collision with the fixed 23, keep only images all in \(\{2,\ldots,22\}\). Of the maps giving a tetrahedral increment congruent to 1 modulo 23, there are 144. Exactly two give **integer increment one**. One is the identity. The other is
\[
            x\longmapsto \frac{x+6}{12x+12},\qquad
            (3,11,19;14)\longmapsto (16,22,14;18).
\]
Its determinant is 9 modulo 23. Thus there is another ordinary positive edit
\[
 (14,16,22,23,25)\longmapsto(18,18,18,23,25),
 \qquad 7530\longmapsto7531.
\]
Here the coordinate permutation acts on the changed types. The two pinned row values are reinstated separately: for instance the transformation sends field coordinate 0 to 12.

The finite model is the span over \(\mathbb F_2\) of \(\{\infty\}\cup(a+R)\), where \(R\) is the set of nonzero squares. The checker verifies that every one of the 6072 maps preserves a basis of this code, hence acts by genuine Leech coordinate isometries in the Golay model. The tetrad \(D=\{3,11,14,19\}\) also determines one of the Mathieu sextets: the five octads through it remove \(D\) to give disjoint tetrads partitioning its complement. Distinct octads meet in at most four points by minimum distance eight; the exact count also follows from the Steiner property. The extra structure supplies a finite search and a second seed. [Wilson's Leech construction](https://webspace.maths.qmul.ac.uk/r.a.wilson/talks_files/Leech.pdf) · [Projective quadratic-residue model, §2](https://arxiv.org/abs/2611.01075) · [Coordinate checker](leech_check.py)

**PROVED.** The second seed belongs to the infinite identity
\[
        F(y-s)+F(y-2)+F(y+s)+1=3F(y),\qquad y=s^2+2,\quad s\ge2.
\]
Indeed \(F(y-s)+F(y+s)=2F(y)+ys^2\), and \(F(y)-F(y-2)=(y-1)^2\). There is a converse within this class of three-row moves. Fix an integer displacement \(h\ge1\) and an integer gap \(g\). For the source \((y-s,y+s,y-h)\) and the target \((y,y,y)\) their difference obeys
\[
       6g=y[3h(y-h)-6s^2]+h^3-h.
\]
If the centers \(y\) are unbounded, necessarily \(g=F(h)\), by divisibility by \(y\). In that case the solutions are exactly \(y=h+2s^2/h\) subject to integrality and positive rows. For a unit gap only \(h=2\) works, yielding the stated family.

**PROVED, with three actual phases.** For every \(s\equiv4,8\pmod {12}\), \(s>0\), put
\[
 c=y=s^2+2,\qquad d=4y/3,\qquad
 (u,v)=\big(s,-(y+6)/3\big),\qquad P=5y/3+2.
\]
The four source rows are \((c-u,c+u,d+v,d-v)=(y-s,y+s,y-2,P)\). Since \(d/c=3(2/3)^2\), the order-three map
\[
 R(u,v)=(-u/2-v,\ 3u/4-v/2)
\]
preserves \(cu^2+dv^2\). All three rotations therefore have the same tetrahedral height. An arbitrary fifth singleton \(F(w)\), \(w\ge2\), stays throughout. From any phase it takes at most two forward rotations to reach the edit above and advance
\[
 N=3F(y)+F(P)+F(w)-1\quad\longmapsto\quad N+1 .
\]
The selected unit step itself retains both \(P\) and \(w\). Rotations on the way retain the fifth singleton.

For integrality use \(6\mid y\), \(4\mid s\), \(2\mid(y+6)/3\). Write \(b=(y+6)/3\). The three offset pairs are \((s,-b),(b-s/2,b/2+3s/4),(-b-s/2,b/2-3s/4)\). The largest absolute first coordinate is at most \(b+s/2\), and the largest absolute second coordinate is \(b\), since \(b/2\ge3s/4\). The smallest row is at least two. For \(s\ge8\) the respective largest rows are \(5y/3+2,3y/2+1+3s/4,3y/2+1-3s/4\), strictly decreasing (in the last phase either pair may realize a tie at \(s=8\)). Hence the diagrams remain different as unordered multisets. At \(s=4\) they are \((14,16,22,32),(12,17,24,31),(8,23,25,28)\). With fifth singleton 25 the new rotating witness advances **10962 to 10963**. Holding 23 in the earlier 7530 witness was a different choice of fourth row.

These starting heights form a sparse class. A positive height at most \(X\) requires \(s=O(X^{1/6})\) and \(w=O(X^{1/3})\), giving at most \(O(X^{1/2})\) distinct starts. Keeping the two arbitrary pins while discarding the rotation condition instead gives at most \(O(X^{5/6})\) starts for this three-row identity. Neither bound limits other rotation templates.

## Two consecutive unit gates

**PROVED.** For every \(s\ge2\), with \(y=s^2+2\), the four-row sequence
\[
 (y-s,y+s,y-2,y-2)
 \longrightarrow(y,y,y,y-2)
 \longrightarrow(y-1,y-1,y-1,y+1)
\]
advances twice by one. Any fifth singleton can remain fixed in both steps. The first arrow uses the three-row edit. The second uses
\(F(y+1)-3F(y)+3F(y-1)-F(y-2)=1\). This statement supplies a positive four-row path without requiring the norm rotation.

**FINITE-EXACT at the original height.** Retain both rows 23 and 25. Then
\[
   (3,11,19)\ \longrightarrow\ (14,14,14)\ \longrightarrow\ (2,6,20)
\]
has successive three-row heights 1364, 1365, 1366. With the two anchors this is **5988 through 5990**. The adjacent residuals 1363 and 1367 each fail even with a zero allowed. Enumeration of unordered triples of centered indices 1 through 20 is exhaustive because \(F(21)=1540\). Thus this consecutive window is maximal with the two anchors fixed. A further doubly pinned instance occurs at \(s=8,y=66\) in the rotating family: the triple after \((66,66,66)\) can be \((5,17,95)\), again adding one.

There is a two-step variant in the genuine three-phase construction: take its fifth singleton to be \(y-2\). After rotation into position the first unit step reaches \((y,y,y,P,y-2)\), then the cubic stencil gives \((y-1,y-1,y-1,P,y+1)\). The row \(P\) survives both unit steps. The singleton designated *before* the preliminary rotations was \(y-2\) and is consumed in the last step. These two marking requirements differ.

## How far the finite projective search reaches

**FINITE-EXACT across all integral affine lifts.** Allow the projective image to use every finite field site, write its representatives in \(1,\ldots,23\) (0 as 23), then replace each representative \(x\) by \(ax+t\) with arbitrary nonzero integer \(a\) and integer \(t\). Restore the index lower bound 2 afterward. This gives exactly nine distinct positive ordered-role unit edits, with the three old indices sorted:
\[
\begin{array}{c|r@{\qquad}c|r@{\qquad}c|r}
 (3,11,19)&14&(6,18,36)&26&(13,14,25)&19\\
 (14,16,22)&18&(44,49,58)&51&(46,50,63)&54\\
 (79,82,100)&88&(92,100,112)&102&(242,256,274)&258
\end{array}
\]
Here each new list is three copies of the indicated index. Let \(D_j\) be three times the new \(j\)-th power minus the sum of the old \(j\)-th powers. Multiplying an affine unit identity by six gives
\[
         6=a^3D_3+3a^2tD_2+a(3t^2-1)D_1.
\]
Consequently \(a\mid6\). For each allowed \(a\), the shift equation is at most quadratic. It cannot be identically a unit equation: \(D_1=D_2=0\) would force all three old indices to equal their common mean by the zero-variance equality case. The checker solves every shift via integer discriminants, including both signs of \(a\). The new nonlinear identity above goes beyond this finite set.

## Why the Monster can synchronize phases unavailable to the Leech lattice

**PROVED.** If a 24-dimensional rational positive definite quadratic space admits an isometry of order 69, its Gram determinant has square class 69. Indeed \(\varphi(69)=44\) excludes a primitive 69th eigenvalue, so the minimal faithful decomposition consists of a degree-22 cyclotomic 23-piece and a degree-two cyclotomic 3-piece. The summands are orthogonal because the two sets of complex eigenvalues are closed under inversion and disjoint.

For a prime \(p\in\{3,23\}\) the standard such piece is the rational augmentation subspace of the permutation \(p\)-cycle. Its root basis \(e_i-e_p\) has Gram matrix \(I+J\) and determinant \(p\). Compare any other invariant positive form by the endomorphism \(T\) satisfying \(B(x,y)=B_0(Tx,y)\). On this irreducible cyclotomic summand the commutant is \(K=\mathbb Q(\zeta_p)\), since a cyclic vector identifies it with the regular module for \(K\). The adjoint on this commutant sends \(\zeta_p\) to \(\zeta_p^{-1}\), so symmetry forces \(T\in K^+\). Its rational determinant is \(N_{K/\mathbb Q}(T)=N_{K^+/\mathbb Q}(T)^2\). Hence the product determinant has square class \(3\cdot23\). The example \(A_{22}\oplus A_2\) realizes it in the minimal dimension 24; the lower bound follows from the same cyclotomic degrees.

The Leech lattice is unimodular, so its rational space rules out **every** order-69 isometry, including ones beyond coordinate permutations. An order-three symmetry cannot even normalize a specified order-23 subgroup there: \(\mathrm{Aut}(C_{23})\) has order 22, so such normalization would give commuting generators and an element of order 69. By contrast, the Monster has two classes 69A and 69B, and their order-three subgroups have generators in 3A. The Atlas lists centralizer order 552 for both order-23 classes. This gives an exact distinction between two possible carriers of the 23-position clock and the ternary phase. The numeric unit identity needs neither a Monster action on row indices nor simultaneous commuting symmetries in the Leech lattice. [Monster class table and power maps](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) · [Verification of the Monster character table](https://arxiv.org/abs/2412.12182) · [Earlier Monster aliquot square through 23](../dyadic29_prime_pentagon_monster_aliquot_20261130/README.md)

Run `python3 -B leech_check.py` in this directory to replay the coordinate and affine censuses and check the positive integral phase diagrams for the stated progression through \(s=1000\).
