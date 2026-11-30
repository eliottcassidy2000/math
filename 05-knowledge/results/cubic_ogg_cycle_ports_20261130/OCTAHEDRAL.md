# The seed's octahedral quotient, its two modular cubics, and an exact rank-six comparison

Put \(E=E_6:y^2=x^3-36x\). For a function \(f\), write \(E^{(f)}\) for the quadratic twist \(y^2=x^3-36f^2x\). Take the fixed genus-five seed \(w^2=D(t)\), with \(D=t^{12}-33t^8-33t^4+1\). The old rank over the rational parameter is three. [Seed and explicit factors](../hopf_pullback_socket_metagraph_20261130/PULLBACK.md)

### A cubic that actually occurs in this seed

**PROVED.** Write
\[
 F=t^8+14t^4+1,\quad H=t(t^4-1),\quad
 z=(t^4-1)^2/t^4,\quad j(z)=(z+16)^3/(108z^2).
\]
Then \(F^3-D^2=108H^4\) and \(J(t)=F^3/(108H^4)=j(z)\). The degree-24 quotient of the \(t\)-line has zeros of index 3 at the eight roots of \(F\), points of index 2 above 1 at the twelve roots of \(D\), and six poles of index 4, including infinity. The three polynomials have simple disjoint roots as used here, and the displayed indices exhaust Riemann–Hurwitz. Over \(\mathbb C\) the transformations \(t\mapsto it\) and \(t\mapsto(t+1)/(t-1)\) preserve \(J\), by substitution. The group they generate is transitive on its six poles; the stabilizer of zero has order at least four. The resulting deck group therefore has order 24, the octahedral action. Pulling back to \(w^2=D\) doubles the index just over 1, giving a degree-48 map with ramification profiles \(3^{16},4^{12},4^{12}\). This makes the seed a complex surface cover of the orbifold of signature \((3,4,4)\). Clark and Voight identify its triangle group's invariant quaternion algebra over \(\mathbb Q\) as having discriminant 6. The signature argument supplies no congruence level for the particular genus-five cover. [Clark–Voight, example for (3,4,4)](https://jvoight.github.io/articles/triangle-031622.pdf) · [Paulhus's elliptic factors for this genus-five curve](https://mathweb.ucsd.edu/~kedlaya/ants10/paulhus/paper.pdf)

The intermediate cubic has one total ramification value 0 and two simple ramification values 1 and infinity, since
\[
 j(z)-1={(z-32)^2(z+4)\over108z^2}.
\]
Its polynomial \((z+16)^3-108Jz^2\) has discriminant \(2^{20}3^9 J^2(J-1)\). The cubic is non-Galois and its Galois group is \(S_3\). The discriminant subfield is the rational field \(\mathbb Q(J)(\sqrt{3(J-1)})\); the full splitting field is also rational, with parameter \(v\) satisfying \(z=v^2-4\). Indeed \(\sqrt{3(j(z)-1)}=(z-32)v/(6z)\). On the original seed line \(v=t^2+t^{-2}\) and \(\sqrt{3(J(t)-1)}=D(t)/(6H(t)^2)\). Thus the cubic appears *below* the original parameter; to test for a new section one can apply the same map *above* it as follows.

### Varying exactly which two branch values coalesce at 53

**FINITE-EXACT.** In each row take \(t=h(z)\) as the change of parameter in \(E^{(D(t))}\). The first row is a good-reduction control at 53. For each remaining row, the named two branch values of \(j\) now have equal reduction and the third stays distinct.

| cubic \(h\) | coalescing inputs among the branch values of \(j\) | remainder on removing the full old Frobenius polynomial and dividing by \(X^2+2X+5\), at 5 |
|---|---|---|
| \(j\) | none | \(-46702656X+59920560\) |
| \(53j\) | \(0,1\) | \(-46702656X+59920560\) |
| \(53/j\) | \(1,\infty\) | \(-46702656X+59920560\) |
| \(53/(j-1)\) | \(0,\infty\) | \(-669404736X+858861360\) |

The coefficients are applied in the fixed seed coordinate and the three old maps survive by trace after pullback. The numerator of \(D(h)\) after clearing a twelfth-power denominator is squarefree of degree 36 with good reduction at 5 in all four cases. The genus-17 characteristic polynomial is divisible by the full genus-five seed polynomial; the displayed nonzero remainders rule out every new rational \(E\)-factor. Each rational cubic therefore has **rank exactly three**. The identity \(j=4/(2-u^3+3u)\) with \(u=2(z-8)/(z+16)\) records its precise relation to the earlier polynomial cubic chart.

Each of the four changes also has **rank three on its rational degree-six Galois closure**. For an \(S_3\)-extension, decompose the rational section space into trivial, sign, and standard representations of multiplicities \(a,b,c\). The base rank is \(a\), the rank in the discriminant subfield is \(a+b\), the cubic rank is \(a+c\), and the full rank is \(a+b+2c\). A transposition has a one-dimensional fixed space in the standard representation. Here \(a=3\), \(c=0\) by the calculation, and \(b=0\) because the discriminant subfield is rational and the quadratic-change theorem applies. The same identity shows that a fourth copy in any cubic whose discriminant subfield is rational would give rank five or more over its Galois closure. [Quadratic exclusion](../rational_branch_collision_20261130/QUADRATIC.md) · [Three sheet characters in the explicit graph cover](TOURNAMENTS.md)

### Trying the second modular degeneracy map

**PROVED.** The involution \(w:z\mapsto16/z\) exchanges the two normalized modular functions
\[
         j(z)={(z+16)^3\over108z^2},\qquad
         j(wz)={4(z+1)^3\over27z}.
\]
Multiplying these by 1728 gives precisely the two elliptic \(j\)-invariants recorded by a cyclic 2-isogeny. To verify this directly take \(y^2=x(x^2+ax+b)\) and quotient by \((0,0)\), giving the coefficients \((-2a,a^2-4b)\). The usual invariant is \(256(a^2-3b)^3/[b^2(a^2-4b)]\); with \(z=a^2/b-4\) it equals \(1728j(wz)\), and the quotient has invariant \(1728j(z)\). Passing to the dual sends \(z\) to \(16/z\). Thus these are actual degeneracy maps on \(X_0(2)\). [Modular curves and cyclic isogenies](https://math.mit.edu/classes/18.783/2022/LectureNotes20.pdf)

At level 88 the common modular source supplies four independent maps to one elliptic curve. For this construction the two rational cubics pull the seed back to *different squareclasses*, and this persists under **every common rational Möbius reparameterization** \(M\) of their target. Indeed let \(S=M^{-1}(\{D=0\})\) on the normalized modular invariant line. Its twelve points are nonrational, so all avoid the three special values \(0,1,\infty\). Poles of \(D\circ M\) have even order. If \(D(Mj(z))\) and \(D(Mj(wz))\) had equal squareclass over \(\overline{\mathbb Q}(z)\), their odd branch supports would coincide. For any elliptic curve with normalized invariant in \(S\), every cyclic subgroup of order two gives a point unramified under the first degeneracy map. The invariant of the quotient must therefore belong to \(S\) under the second map. But no nonempty finite subset of nonspecial elliptic invariants over \(\mathbb C\) is closed under all 2-isogenies: starting with a lattice of parameter \(\tau\) in the upper half-plane gives the infinite chain \(2^m\tau\), whose invariants tend to infinity by the Fourier expansion at the cusp. This proves the obstruction for all common target gauges. It rules out identifying the two sets of old sections by this prescription and leaves other methods for constructing a cubic gain open. [Level-88 independence computation](../rational_branch_collision_20261130/LEVEL.md)

For the identity transformation \(M\), both actual branch polynomials have degree 36, and a rational polynomial gcd calculation gives 1. Their product has 72 distinct roots. Over
\[
 K=\mathbb Q(z)\big(\sqrt{D(j(z))D(j(wz))}\big)
\]
the twist comparison *does* give **rank exactly six**. Its smooth base has genus 35. The invariant sections of \(E^{(D(j))}\) have rank three. The anti-invariant sections over this quadratic field are identified with the rational sections of \(E^{(D(j(wz)))}\) up to torsion after tensoring with \(\mathbb Q\); this latter twist also has rank three by the source coordinate change \(z\mapsto16/z\). The two signs prove independence of all six. The cost of retaining both old triples on one twist is visible in the 72 branch points of this specific comparison extension.

Run `gp -s 128M -fq octahedral.gp`. The replay checks both modular maps, the factorization through the seed, the splitting field identities, all four full-polynomial Frobenius tests, and the exact branch-polynomial gcds.
