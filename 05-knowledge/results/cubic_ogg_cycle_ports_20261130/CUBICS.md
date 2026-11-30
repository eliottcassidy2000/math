# A fourth compatible elliptic factor on the boundary of a non-Galois rational cubic family

Let \(E:y^2=x^3-36x\), \(D(t)=t^{12}-33t^8-33t^4+1\), and \(C_0:y^2=D(t)\). The three independent rational maps from \(C_0\) to \(E\) pull back under every cubic parameter change. The [quadratic rigidity theorem](../rational_branch_collision_20261130/QUADRATIC.md) uses a single node and one positive-genus normalization. The construction below changes that reduction. The old maps all live on the main component and an actual fourth map lives on two new components.

## Prescribing the two elliptic tails

**PROVED over the characteristic-zero degeneration.** Set \(d^2=2\) and define
\[
 C_d=D'(d-1)/8=2952d-4176,\qquad
 A+Bd=-\frac{36}{2d C_d^2}=-\frac{4756+3363d}{1152}.
\]
The letters \(A,B\) denote rational numbers. With a second parameter \(z\), put
\[
 h_z(u)=-1+\frac{u^3+6u+z^4(u^2-2)(A+Bu)}{3u^2+2}.
\]
Each choice of rational \(z\) retains the rational parameter \(u\). At \(z=0\), \(h_0+1-d=(u-d)^3/(3u^2+2)\), and conjugation gives the companion identity at \(-d\). For generic \(z\) there are four distinct simple critical points. Indeed, with \(v=z^4\), the discriminant of the derivative numerator obtained from the displayed numerator and denominator of \(h_z+1\) is
\[
 -v^2(1121v-384)(16904333611v+384)
 (15079691v^2+5165568v+1769472)/4076863488 .
\]
The finite map has degree three since the numerator and denominator have nonzero resultant generically. Each simple ramification gives a transposition, so the geometric monodromy is \(S_3\). All positive integers \(z\) in the census below have these properties.

Consider \(X_z:y^2=D(h_z(u))\). At the triple fiber over \(d-1\) take the chart \(u=d+z^2s,\ y=z^3Y\). Reducing at \(z=0\) gives
\[
                 Y^2=C_d s\big(s^2+2d(A+Bd)\big).
\]
All three roots are distinct. The coordinate change \((X,Y_E)=(C_ds,C_dY)\) identifies this elliptic tail with \(E\) over \(\mathbb Q(d)\), by the defining equality \(2d(A+Bd)C_d^2=-36\). The conjugate chart gives the same identification on the other tail. This is why the coefficients were chosen in the quadratic branch field.

The normalization of the main component has genus 15. Its branch divisor is obtained from the 36 zeros counted with multiplicities of the homogeneous pullback of \(D\) by \(h_0\), by changing the multiplicity three at \(d,-d\) to one at each. All other preimages are simple. In each of the two collision disks the three marked points separate on the displayed scale. Attaching the two new parameter lines at \(d,-d\), the quadratic cover is ramified on each side of the corresponding attaching point because a cluster contains three branch points. Each tail therefore attaches at its unique point at infinity by one node. Equivalently this follows by separating the branch sections by successive blowups and normalizing the double cover; intervening rational components contract. The arithmetic genus is \(15+1+1=17\), equal to that of the smooth generic curve, and the dual graph is a tree. The charts work without ramifying the base since the required normalization of the vertical coordinate divides by \(z^3\). [Odd clusters and principal components of hyperelliptic curves](https://arxiv.org/abs/1808.02936)

The two tail identifications and the constant origin on the main component define a morphism on the whole stable fiber: their values agree at the two nodes. Conjugation interchanges the two formulas, so the map is defined over \(\mathbb Q\). Its push–pull pairing with itself is multiplication by 2, the sum of the two degree-one contributions. The three old maps factor through the main Jacobian and give zero on both tail Jacobians. Their pairings with this fourth homomorphism vanish. The compact-type special Jacobian thus contains **exactly four** copies of \(E\) up to rational isogeny. Indeed the normalized main component has exactly the three inherited copies by direct Frobenius division at 53. The conjugate tail pair contributes \(\operatorname{Res}_{\mathbb Q(\sqrt2)/\mathbb Q} E\sim E\times E^{(2)}\); the diagonal and difference give the two signs. The quadratic twist has trace +2 at 5 while \(E\) has trace −2, proving the two are not rationally isogenous. This gives the [level-88 independence test](../rational_branch_collision_20261130/LEVEL.md) on the entire boundary product.

**First failed lifting step.** On a smooth genus-17 member the 36 hyperelliptic branch points must all belong to the four fibers of the quotient-line map above the four elliptic 2-torsion values, after translating by the image of a Weierstrass point over algebraic constants. For a map of degree \(n\) there is capacity \(4n\) in these fibers, so \(n\ge9\). Consequently neither the displayed degree-two boundary map nor its double (degree eight) extends with that degree to such a member. The [integral specialization argument](NODES.md) also excludes every independent map on smooth members at these collision primes. The degree obstruction follows over algebraic constants and also applies to rational maps.

**FINITE-EXACT on rational members.** For \(p=5,53\) and \(p\mid z\), the triple clusters specialize at the two conjugate old roots \(-1\pm\sqrt2\), with degree-three map reduction still intact. The same two rescaled charts and the same compact-type reduction hold over unramified residue extensions: \(2d(A+Bd)C_d^2=-36\) is a unit and the 32 residual branch points on the main component are distinct. The conjugate tail pair has abelian factor \(\operatorname{Res}_{\mathbb F_{p^2}/\mathbb F_p} E\), which contains \(E\) over the *original* residue field by diagonal inclusion and trace; their composite is multiplication by two. Thus one gets genuine extra Frobenius divisibility at **both** primes. The identical construction works at every prime \(p>3\) dividing the integer \(z\): the seed discriminant is \(2^{68}3^{24}\), the norm of \(C_d\) is \(2^7 3^4\), and the central map has good degree-three reduction there. If 2 is a square modulo \(p\), the two tails individually give rational residue-field factors. Thus this family can pass arbitrarily many chosen local tests at once.

| Integer choices of \(z\) | First ruling-out primes and counts |
|---|---|
| \(265n,\ 1\le n\le512\) | \(7:293,\ 11:160,\ 13:54,\ 17:2,\ 19:2,\ 23:1\) |
| \(265\cdot7\cdot11\cdot13\cdot17\cdot19\,n,\ 1\le n\le64\) | \(23:51,\ 29:10,\ 31:2,\ 37:1\) |

Every one of these 576 non-Galois cubics leaves rank exactly three. Each exclusion uses a smooth reduction, verifies the entire old Frobenius polynomial divides, and excludes the target factor from the quotient. The first row already has both prescribed extra local factors. In the second row the same pair of exact tail identities works at all seven selected primes, including those where the two tails separate over the prime field. For the generic two-variable family over rational constants, the smooth rank-three specialization at \(z=265\) also excludes an extra geometric-family homomorphism defined over \(\mathbb Q(z)\) to the constant target: specialization of homomorphisms across good reduction is injective, and here the old three already exhaust the rational specialization. This last argument addresses rational homomorphisms defined over that parameter field. The [uniform local theorem and unit tests](NODES.md) exclude all integer specializations and restrict the remaining rational parameters independently of height.

## A complete cubic census at 5

**PROVED from a finite-exact calculation.** For a rational cubic with good reduction as a degree-three map at 5 in some integral model of the source, a fourth rational copy requires its reduction to be a **cyclic cubic whose two totally ramified values are a conjugate pair of seed roots**. Good reduction here keeps the target in the displayed seed coordinate. Cubics losing degree at 5 give another case.

Enumerate pairs \((N,Q)\) of homogeneous binary cubics, modulo a common scalar. Remove their common-factor locus. The operators \(u\mapsto u+1,1/u,2u\) generate the full source \(\operatorname{PGL}_2(\mathbb F_5)\) of order 120. The 75,000 genuine maps form 645 orbits. For \(F=Q^{12}D(N/Q)\), the groupings by residue geometry are:

| Type at 5 | Source orbits | Map count | New \(E\) in normalized main Jacobian |
|---|---:|---:|---|
| Smooth, trivial deck group | 507 | 60,840 | zero |
| Smooth, cyclic deck group | 12 | 480 | zero |
| Two conjugate double roots | 108 | 12,960 | zero |
| Two conjugate triple roots | 18 | 720 | zero on the main component; tails can contribute |

The total of the displayed orbit sizes is 75,000. The local screen divides \(\operatorname{Frob}(J_{F/\gcd(F,F')^2})\) by the whole old polynomial in the smooth and double-root cases, then tests divisibility by \(X^2+2X+5\). Here the notation \(J_G\) refers to \(\operatorname{Jac}(y^2=G)\). At ordinary nodes the remaining weight-one abelian part comes from the normalization; resolving the nodes introduces only rational components. If double roots were already present in characteristic zero, their cancellation gives the same normalization. In all 18 triple cases, dividing by the square of the *radical* of the repeated factor yields a normalized genus-15 component whose Frobenius polynomial also has zero extra target multiplicity. Additional elliptic factors in reduction must come from positive-genus tails, as the construction above demonstrates explicitly. The orbit size 40 verifies a deck group of order three in every such case, and the triple contacts exhaust the four units of ramification allowed for a separable cubic. At a different prime, the independent positive control \(h=u^3\) contributes two extra local target factors at 7.

## The seed contacts at 53

**PROVED from a finite-exact calculation.** If the cubic has degree-three good reduction at 53 and its reduction has a *simple* ramification point mapping to any one of the twelve seed roots, the fourth copy is impossible. If the rational cubic is generically simply ramified over an entire quadratic pair of seed roots in characteristic zero and retains good map reduction at 53, the same exclusion works even in the triple-contact reduction: in that case the two necessary square factors were already canceled before reduction.

To prove this, the six irreducible quadratic factors of \(D\) over \(\mathbb F_{53}\) form one orbit under \(t\mapsto it\) and \(t\mapsto(t-1)/(t+1)\) with \(i^2=-1\). Their multipliers on the binary seed form are 1 and \(-64\), squares in this field. It suffices to take the pair \(-1\pm d\), \(d^2=2\). The unique ramified preimages of these two values are conjugate nonrational points of \(\mathbb F_{53^2}\), so a source affine change over \(\mathbb F_{53}\) takes them to \(\pm d\) in that order. For \(h=-1+N/Q\), impose \(N(\pm d)=\pm dQ(\pm d)\) and \(N'(\pm d)=\pm dQ'(\pm d)\). These four conditions determine the numerator of degree at most three from \(Q=a+bu+cu^2+eu^3\):
\[
 N=b-2e+(3a/2+c)u+(b/2+3e)u^2+(2c-a)u^3/4.
\]
The full denominator space is \(\mathbf P^3(\mathbb F_{53})\). Quotient its normalization redundancy by the source stabilizer of the ordered pair, the non-split torus of order 54. Its generator in the replay is \((u+8)/(4u+1)\), of order 54 as checked on the projective line.

Removing degree drops leaves 2,757 orbits, of which 2,754 have size 54 and three have size 18. Divide the pullback seed by \((u^2-2)^2\). All 2,757 resulting models have genus 15 and are smooth after this cancellation. The target trace at 53 is 14; its old multiplicity is three. Forty orbits pass a preliminary congruence requiring multiplicity at least four for the eigenvalue 14 of the Hasse–Witt matrix. All forty fail full characteristic-polynomial divisibility after subtracting the old Jacobian. For a simple collision that only occurs modulo 53 the double roots are ordinary nodes; the toric contribution supplies no elliptic factor. A triple contact first appearing after reduction can instead produce the two elliptic tails above. The exact local computation isolates these two distinct outcomes.

Reproduce with `python3 cubic_census.py` (Python standard library, PARI/GP) and `gp -s 256M -fq search.gp` in this directory. The cubic census uses no coefficient-height restriction at its two fixed residue primes.
