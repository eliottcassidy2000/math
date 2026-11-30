# A smooth fourth of degree twelve, and the cost of its base

Let \(F(X)=X^3-36X,\quad s=t^2+t^{-2},\quad D(t)=t^{12}-33t^8-33t^4+1\). The identity \(F(s)=D(t)/t^6\) gives the third inherited map on the quadratic twist. A fourth map can instead be built by making a horizontal line cut the same elliptic curve in a conjugate triple.

**PROVED.** For \(\lambda=1/53\), take the smooth projective normalizations of
\[
 B:\quad F(x)=\lambda^2 F(t^2+t^{-2}),\qquad
 X:\quad F(x)=\lambda^2 F(t^2+t^{-2}),\quad w^2=D(t).
\]
The sheet parameter field \(\mathbb Q(B)\) is a non-Galois cubic extension of \(\mathbb Q(t)\). The twist over \(\mathbb Q(B)\) has at least four independent rational sections up to torsion. On \(X\) the fourth map is
\[
                  f=(x,\lambda w/t^3).
\]
Above each seed root \(t=-1\pm\sqrt2\) the three points have \(x=-6,0,6\). They survive as three distinct elliptic 2-torsion images. This construction has genus-ten base \(B\); it does not supply the requested rational parameter. It also gives a check that the degree, the pairing, the labels and the denominator can hold together on a smooth curve.

For the genus, first work on the \((s,x)\)-plane. The projective cubic \(F(x)=\lambda^2 F(s)\) is smooth: affine singularities would equate critical values \(\pm48\sqrt3\) with \(\lambda^2\) times such a value, and the points at infinity are smooth. A rational function root after substituting \(s=t^2+t^{-2}\) would give a nonconstant map from \(\mathbb P^1_t\) to that smooth plane cubic, impossible in characteristic zero. This proves geometric irreducibility. The map \(s(t)\) has critical values \(2,-2,\infty\). Neither \(F(2)=-64\) nor \(F(-2)=64\), scaled by \(\lambda^2\), is a critical value of \(F(x)\). Consequently 24 simple branch points lie over the two finite critical values. The poles at \(t=0,\infty\) have order six and are unramified in the cubic. Riemann–Hurwitz gives \(g(B)=10\); simple ramification makes the connected cubic non-Galois. All twelve roots of \(D\) split into three simple points on \(B\) over algebraic constants, so \(g(X)=37\). The proof works for every \(\lambda\in\mathbb Q^*\setminus\{1,-1\}\). [Exact check at \(1/53\)](line.gp)

For a generic target point \((x,y)\), there are three choices of \(s\) and four of \(t\), after which \(w=yt^3/\lambda\) is determined. Thus \(\deg f=12\). Over any generic point of the old curve the three values of \(f\) lie on a single horizontal line. Their sum in the elliptic group is zero. Trace is adjoint to pullback, giving all three old pairings zero, so the four-map pairing is \(\operatorname{diag}(24,24,12,12)\). This is a positive level-88 test on a **smooth** curve. [Pairing calculation on this seed](../cubic_ogg_cycle_ports_20261130/PAIRING.md) · [Elliptic chord law](https://math.mit.edu/classes/18.783/2023/LectureNotes2.pdf)

## A rational-parameter test for the same construction

**PROVED.** Let \(b(t)\) be an arbitrary nonzero rational function over \(\mathbb Q\), put \(q=D b^2\), and suppose \(F(x)=q(t)\) defines a geometrically connected cubic cover with rational smooth source. Write \(m=\deg q\), let \(k\) count its geometric poles whose orders are not divisible by three, let \(l\) count the odd-order poles among these \(k\), and let \(R\) denote the ramification of \(q\) outside \(0,\infty,\pm48\sqrt3\) (the sum of the indices minus one). Then
\[
                        m\le 18-k-l-3R .
\]
Moreover \(m\) is the degree of the associated map \((x,b(t)w)\) to \(E\). If its source \(w^2=D(t)\) over the cubic sheet curve has genus 17, this construction requires **an even degree between 10 and 18**.

To verify the bound, denote by \(o_0,o_\infty\) the numbers of odd-order zeros and poles. Their sum is 12 since the squareclass is \(D\). Let \(o_+,o_-\) count odd multiplicities above the two finite critical values. In the cubic cover each odd preimage of a simple branch value contributes one ramification, and each of the \(k\) poles contributes two. Rationality requires \(o_++o_-+2k=4\). Let \(n_i\) be the number of distinct points in one of these four fibers of \(q\). Then
\[
 n_0\le(m+o_0)/2,\qquad n_++n_-\le m+2-k,\qquad
 n_\infty\le(m+3o_\infty+4k-2l)/6.
\]
The last inequality follows point by point from the least positive pole order in each parity/divisibility class, respectively \(6,3,2,1\). Riemann–Hurwitz applied now to \(q\) gives \(\sum n_i=2m+2+R\), proving the claim. The commutative diagram \(F(x)=q(t)\) gives degree \(m\) for the quotient-line coordinate \(x\). The rational curve map takes Weierstrass points to rational \(E[2]\). Each Galois orbit of these points has even size because its seed root has even degree. In each of the four distinguished quotient-line fibers the odd local multiplicities are exactly these branch points; hence \(m\) is even. Finally the 36 branch points on a genus-17 member require \(36\le4m\). The evenness conclusion also holds for every rational anti-invariant twist section; a translated map whose ramification images form a nontrivial torsor requires a separate descent check.

If a seed root \(a\) is a zero of \(q\), all three sheets there split over \(\mathbb Q(a)\) with the three distinct labels. If \(a\) is a pole and the cubic sheet curve is unramified there, its pole order must be an odd multiple of three, at least three. Consequently this genus-17 horizontal construction with rational base must split the three sheets over **at least six** of the twelve seed roots, since at most six of those roots can be poles. This is a condition on fibers over their own residue fields.

### Only degrees 12 and 18 can give a non-Galois rational cubic

If \(k=2\), the cubic ramification consists of two totally ramified fibers. The geometric monodromy is cyclic, generated by a 3-cycle. For \(k=0\) or \(1\) the non-Galois case has at most one exceptional pole, which must then be rational. None of the twelve seed roots is rational. It follows that every seed root lying at a pole has pole order divisible by three. Thus all seed fibers are unramified, \(g(X)=17\), and \(m\) is even by the preceding argument. The two finite critical values are conjugate over \(\mathbb Q\), so \(o_+=o_-\), and each is congruent to \(m\bmod2\). Hence \(o_++o_-\) is a multiple of four. This excludes \(k=1\). Now every pole order is divisible by three, so \(3\mid m\). The genus bound and the degree ceiling leave **\(m=12\) or \(18\)**. If a degree-three cover of the line by a rational curve has cyclic *geometric* monodromy but a non-Galois arithmetic field, it need not satisfy this last assertion. Here the target is full geometric \(S_3\).

These conclusions turn the horizontal search with rational parameter into a smaller polynomial problem. Split the binary seed form \(D=D_0 D_\infty\) by assigning the odd-order poles to \(D_\infty\), a union of rational orbits of seed roots. Up to rational constants,
\[
    q=\frac{D_0 B^2}{(D_\infty A^2)^3}.
\]
Indeed a pole order is an odd multiple of three at \(D_\infty\) and a multiple of six at every other pole. Homogenizing gives \(\deg A=(m/3-\deg D_\infty)/2\) and \(\deg B=(m-12+\deg D_\infty)/2\). The numerator of \(q-48\sqrt3\) in reduced homogeneous coordinates must be a square times a quadratic over \(\mathbb Q(\sqrt3)\), up to a constant, since its odd part has degree two. Conjugation imposes the companion equation. A rational sheet curve must also have a rational point. The [exact denominator census](HORIZONTAL-SEARCH.md) tests the full-label degree-12 case up to coefficient height 53 for every nonzero rational scalar.

## The horizontal construction cannot have a genuine collision at 53

**PROVED.** The [local argument at 3](EXTENDED.md) removes degree 12, with no height restriction. Briefly, let \(K=\mathbb Q(\sqrt3)\) and \(c=48\sqrt3\). A point over \(q(t)=c\) cannot have odd residue-field degree over \(K\). In such an odd extension at least one place over 3 would have both odd ramification and odd residue degree over \(K_3\). If \(t\) is integral, \(D(t)\equiv(t^4+1)^3\bmod3\) is a unit there. If \(t\) is nonintegral, \(v(D(t))=12v(t)\). In either case \(v(Db^2)\) is even, whereas \(v(c)\) is odd. Infinity cannot map to the irrational \(c\). All residue degrees over \(K\) in this fiber are therefore even. Removing twice a local multiplicity changes the total degree by a multiple of four, whence \(m\equiv o_+=2\bmod4\). **Only degree 18 remains.**

At degree 18 the inequality above forces \(k=l=R=0\), and every individual fiber-count inequality is an equality. All ramification of \(q\) lies over \(0,\infty,\pm c\). Let \(r=\deg D_\infty\). The map
\[
                           V(t)=q(t)^2/6912
\]
is a degree-36 three-point cover. For clarity, its complete ramification profiles over \(0,1,\infty\), respectively, are
\[
   2^{12-r}4^{3+r/2},\qquad 1^4 2^{16},\qquad 6^r12^{(6-r)/2}.
\]
Here the exponents count geometric places. In particular the four simple places above 1 are exactly the four branch values, in the \(t\)-line, of the desired *sheet cubic* \(F(x)=q(t)\). The twelve seed roots are among the places over 0 and infinity.

At 53 the order of the geometric monodromy group of \(V\) is prime to 53 since it is a subgroup of \(S_{36}\). The tame good reduction theorem for three-point covers gives a smooth, finite, tame model after a finite local extension with target marked by \(0,1,\infty\). All points above those three values specialize distinctly after splitting their residue fields. One way to see the last assertion is to use the tame local form at each branch section: its inverse image is a disjoint union of sections with their original ramification indices. The assertion includes the unramified preimages. [Wewers, *Stable reduction of three point covers*, Theorem 1.2](https://www.numdam.org/article/JTNB_2005__17_1_405_0.pdf)

The resulting good source coordinate agrees with the fixed \(t\)-coordinate up to an integral projective transformation over the extension. Choose any three of the seed roots. They are separated on the good model, as just proved, and on the fixed line, since \(D\) is squarefree modulo 53. A triple with distinct reductions can be sent to \(0,1,\infty\) by an integral projective transformation with unit determinant. Comparing the two triples gives the claim. Thus the four branch values of the sheet cubic remain separate **in the original seed coordinate**, and none collides with a seed root. This excludes every genuine 53-adic branch-value collision for the horizontal method, including ones at arbitrary coefficient height. In the polynomial normal form above with primitive integral \(A,B,D_0,D_\infty\), the scalar multiplying \(D_0B^2/(D_\infty A^2)^3\) must also be a 53-adic unit: a nonunit scalar in either direction would make the reduction of the map \(V\) constant at the Gauss point. A denominator introduced by changing a source coordinate has a different meaning from a collision of branch values.

## What a slope adds

For an actual fourth twist section, subtract its trace after multiplying the section by three. The resulting trace-zero section is nonconstant and preserves all differences of marked images in \(E[2]\), since multiplication by three acts as the identity there. Generically its three conjugates form a line on the Weierstrass cubic. Working in the twisted coordinate \(y/w\) makes this a rational line over \(\mathbb Q(t)\). It cannot be vertical for a nonzero trace-zero section generating the cubic field, since a vertical line contains the rational origin. Thus its equation has the form
\[
       F(x)=D(t)\big(a(t)x+b(t)\big)^2 .
\]
Conversely an irreducible such cubic whose sheet curve admits a rational parameter produces an actual trace-zero section with positive pairing residual. A triple that the section distinguishes at a seed root must go to the three nonzero points of \(E[2]\) after the trace-zero adjustment: they are the only three distinct elements of \(E[2]\) with sum zero. The degree ceiling above used \(a=0\); it does not bound a varying slope.
