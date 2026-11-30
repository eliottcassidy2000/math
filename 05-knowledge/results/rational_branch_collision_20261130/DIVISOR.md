# A discriminant obstruction for any quadratic change of the rational parameter

**PROVED from exact finite calculations.** Write the branch divisor as the zeros of a primitive binary quadratic
\[
       q=A T^2+B T Z+C Z^2,\qquad \Delta=B^2-4AC\ne0 .
\]
The separate scalar in the cover equation can be any nonzero rational number. If the quadratic change adds an elliptic factor over \(\mathbb Q\) isogenous to \(E:y^2=x^3-36x\) to the prescribed genus-five seed, then
\[
  315{,}565{,}281{,}217{,}439
  =11\cdot29\cdot43\cdot53\cdot107\cdot131\cdot173\cdot179
  \quad\mid\quad\Delta .
\]
The branch points may be a conjugate pair. This excludes every branch form with \(\max(|A|,|B|,|C|)\le7{,}944{,}372\) since \(|\Delta|\le5\max(|A|,|B|,|C|)^2\). These are coefficients in the seed's displayed coordinate. When the points are themselves rational, the stronger eleven-prime bound concerns their determinant. [Split-pair theorem](SIEVE.md)

## Why a conjugate pair must also collide at these eight primes

Put \(D=t^{12}-33t^8-33t^4+1\). The complementary curve has equation \(v^2=\kappa qD\), with common square factors removed. Take one of the eleven primes in the split test and suppose \(p\nmid\Delta\). A split reduction is excluded by that test. For an irreducible reduction the leading coefficient is a unit. Absorb it into the scalar so the reduction of the quadratic is monic. Since \(D\) splits into six distinct irreducible quadratics at each of these primes there are two cases.

* For a quadratic coprime to \(D\) the unit model has good reduction. For a smooth unit case the two Frobenius polynomials to test are \(X^2\pm a_p(E)X+p\).
* If \(\bar q\mid\bar D\), a unit model has two ordinary geometric nodes at conjugate roots. Dividing the vertical coordinate by \(\bar q\) gives the normalization with equation \(v^2=\bar D/\bar q\), up to the unit twist. The normalization has genus four. Over the maximal unramified extension the separated roots of \(q\) and \(D\) lift by Hensel's lemma. The only collisions are the two pairs over these nodes. The nodal model is semistable, and resolving the thickness of a node adds rational components. Its weight-one abelian part is the Jacobian of the normalization. A good-reduction elliptic summand must appear in that part. If \(q\) already divides \(D\) over the rationals, cancelling the common square immediately gives the same smooth genus-four test.

For both cases an odd scalar valuation is impossible. On the untwisted semistable prime-to-\(p\) representation inertia is unipotent. An inertia element nontrivial under the ramified quadratic character acts with all eigenvalues \(-1\) after twisting. A good elliptic factor has trivial inertia. All the statements concern rational factors, so the residue field used for the Frobenius comparison is \(\mathbb F_p\). [Semistable abelian and toric parts, Dokchitser–Dokchitser–Maistret–Morgan](https://arxiv.org/abs/1808.02936)

The table counts monic irreducible quadratics over each residue field, with each polynomial counted once if either unit squareclass passes. The fourth column counts smooth polynomials passing the preliminary Hasse–Witt check. Their full integer Frobenius polynomials decide the last column. All six overlapping quadratics are tested on their normalizations. At 53 this resolves all 24 cases left open by the earlier Hasse–Witt test (its table counts signed cases).

| Prime | All irreducibles | Passing overlaps out of six | Smooth preliminaries | Smooth exact positives |
|---:|---:|---:|---:|---:|
| 5 | 10 | 0 | 4 | 4 |
| 11 | 55 | 0 | 0 | 0 |
| 29 | 406 | 0 | 12 | 0 |
| 43 | 903 | 0 | 28 | 0 |
| 53 | 1,378 | 0 | 24 | 0 |
| 107 | 5,671 | 0 | 76 | 0 |
| 109 | 5,886 | 0 | 168 | 12 |
| 131 | 8,515 | 0 | 48 | 0 |
| 149 | 11,026 | 0 | 124 | 4 |
| 173 | 14,878 | 0 | 192 | 0 |
| 179 | 15,931 | 0 | 104 | 0 |

The program uses the eight seed symmetries proved in the [split census](SIEVE.md). For an irreducible \(t^2+bt+c\), the involutions \(-t,1/t\) send the coefficient pair to \((-b,c),(b/c,1/c)\). The Cayley transformation gives \((2(1-c)/(1-b+c),(1+b+c)/(1-b+c))\). The denominators are nonzero by irreducibility. Projective change of variable preserves the two-sign predicate for smooth models and for the normalizations. Each field's orbit coverage is checked against \(p(p-1)/2\). For a direct independent enumeration below 54, use all \((h,k)\) with \(h\in\mathbb F_p,1\le k\le(p-1)/2\) in \((t-h)^2-2k^2\). Here 2 is nonsquare at every listed prime.

## An actual rational-parameter search on the conjugate side

Take \(L=5{,}125{,}095{,}732{,}252{,}426{,}799\), the product of the ten listed primes other than 5. Let
\[
      q=(t-h)^2-2k^2,\qquad h=1+5i,\qquad k=L(3+5j),\qquad -25\le i,j\le25.
\]
Each branch field is \(\mathbb Q(\sqrt2)\). Each conic has the rational parameter \(t=h+(z^2+2k^2)/(2z)\), obtained by setting \(z=t-h+\sqrt q\). Modulo 5, the pair \((h,k)=(1,2)\) gives a smooth complementary curve whose Frobenius polynomial contains the target factor. At each of the other ten specified primes the given monic equation has nodal normalization equal to the seed. Thus all choices were made to preserve these local elliptic factors.

**FINITE-EXACT.** Each of the 2,601 conics fails at another smooth prime even for a geometric new copy. The first exclusions in prime order \(7,13,17,19,23,31,37,41\) number \(0,1481,79,958,63,13,6,1\). At each exclusion the ratios of the complementary Frobenius eigenvalues to those of the target are never roots of unity. This excludes factors after any finite extension of the residue field and accounts for every rational scalar twist. The general discriminant theorem above is about rational copies. At 53 its collision conclusion feeds into the [all-height, all-degree elliptic-map exclusion](QUADRATIC.md).

Reproduce with `gp -s 128M -fq divisor.gp` and `gp -s 128M -fq sieve.gp` in this directory.
