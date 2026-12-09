# An exact multiplicity-lowering operator, and its sharp degree cost

**PROVED** for the polynomial comparator defined below. This constructs a small test object for a Stepanov-type arithmetic theory. It is not abc, a construction of an absolute shtuka, or a reconstruction of an unpublished proof.

## Inheritance and target

The [marked arithmetic atlas](arithmetic_comparison_atlas_20261208/README.md) describes the three bad-place contacts of the quartet \((\infty,0,1,x)\). The [projective interpolation board](alpoge_statement_archive_arithmetic_perspective_board_20261208.md) retains the p-adic ranks; its Klein-four example obstructs choosing one locally good minor at every place. The [Frobenius–Wronskian ledger](wronskian_frobenius_20261019/WRONSKIAN_FROBENIUS_TRANSFER.md) separates characteristic-zero nonvanishing from integral depth. The [first absolute-shtuka charts](absolute_shtuka_first_charts_20261208/README.md) distinguish one-prime maps from a descent object. Here we ask whether the elementary Frobenius comparator can lower exactly one unit at each marked contact, glue all selected places into a single section, and do so at bounded archimedean degree.

For classical context see [Buium's arithmetic differential calculus](https://arxiv.org/abs/1308.5194) and [Beelen–Datta–Ghorpade on finite-projective vanishing ideals](https://arxiv.org/abs/1801.09139). The [public RH note](https://alpo.ge/remark.pdf), steps 8–16, makes a different proposal for its analytic problem: theta-lift multiplicity, integral structures across characters, and a cost estimate. It is a reason to distinguish a cheap local operator from cheap global multiplicity, not evidence that the results below reproduce that method.

## 1. The split Frobenius bracket

Write \(D(X,Y)=XY(X-Y)\), and for any prime power \(q\) write \(M_q(X,Y)=X^qY-XY^q\). Over a number field \(K\), let \(\mathfrak p\) have norm \(q\); write \(v=v_{\mathfrak p}\) with \(v(\pi)=1\). For an integral \(\mathfrak p\)-primitive pair \(P=(a,c)\), \(M_q(P)/\pi\) is integral locally. If \(r=v(D(P))>0\) and \(D(P)\ne0\), then
\[
          v(M_q(P)/\pi)=r-1.
\]
Indeed \(M_q/D=(X^{q-1}-Y^{q-1})/(X-Y)\). Its values at \((0,1),(1,0),(1,1)\) are \(1,1,q-1\), all units at \(\mathfrak p\). Take the divided bracket as valued in the inverse ideal \(\mathfrak p^{-1}\) to remove the uniformizer choice. At good reductions the divided bracket may carry additional depth, which should not be mistaken for an abc boundary contribution.

Over \(\mathbb Q\), put \(f_p=M_p/p\) for each rational prime. For any \(P=(a,c)\) primitive and away from the anchors, let \(\Delta=|D(P)|\). Then for any finite \(S\)
\[
   \gcd\bigl(\Delta,\{f_p(P):p\in S\}\bigr)
    =\Delta\Big/\prod_{p\in S,\ p\mid\Delta}p.
\]
Indeed the \(p\)-row has exact loss one at \(p\mid\Delta\); every other row is divisible there to full depth. This is an additive sum of ideals, not the product of the rows. With \(S\) covering the support this gives the excess above the radical, using an actual integer-valued bracket. For example, the full depth of a contact at the marked point 1 is lowered just as at 0 and infinity. Reductions alone report only the contact bucket.

## 2. Sharp cost of a single global homogeneous comparator

Let \(S\ne\varnothing\) be a finite set of finite primes of \(K\), \(R=\prod_{\mathfrak p\in S}\mathfrak p\), and \(Q=\max_{\mathfrak p\in S}N\mathfrak p\). Seek a homogeneous \(F\in R^{-1}[X,Y]\) (each coefficient in the inverse fractional ideal), with:

1. \(F(P)\) integral over \(K\) for every integral globally primitive pair \(P\);
2. at every \(\mathfrak p\in S\) and every such pair with \(0<v_{\mathfrak p}(D(P))<\infty\),
\[
                    v_{\mathfrak p}(F(P))=v_{\mathfrak p}(D(P))-1 .
\]

The least possible degree is **\(Q+1\)**, except when \(Q=3\) and \(S\) contains a residue field of size 2; then it is **5**. Moreover a comparator of every larger degree exists. Any comparator satisfies
\[
 (D(P),F(P))=(D(P))\prod_{\mathfrak p\in S,\ v_{\mathfrak p}(D(P))>0}\mathfrak p^{-1}
\]
as an equality of integral ideals for each primitive \(P\) away from the anchors.

**Necessity.** Approach each anchor with arbitrarily deep global affine pairs \((t,1)\), \((1+t,1)\), \((1,t)\) as \(t\in\mathfrak p^k\setminus\mathfrak p^{k+1}\). The exact loss condition and local continuity force \(F\) to vanish at each anchor, so \(F=D G\). Division by the primitive monic factors (viewed in the appropriate variable) preserves the inverse-ideal coefficient bound. At \(\mathfrak p\) put \(g_{\mathfrak p}=\overline{\pi G}\); exact loss forces this homogeneous form to be nonzero at all three anchors. Conversely, checking that condition on the reductions suffices for exact loss. Similarly \(\overline{\pi F}=Dg_{\mathfrak p}\) must vanish on every point of \(\mathbf P^1(\mathbb F_q)\) by condition 1: all affine directions have a global lift with second coordinate 1 and infinity has a lift with first coordinate 1. A homogeneous polynomial vanishing on those \(q+1\) points is divisible by the product of their \(q+1\) distinct linear forms, i.e. by \(M_q\) up to a unit. Since \(g_{\mathfrak p}\ne0\), this proves \(\deg F\ge q+1\). At \(q=2\), a degree-four \(F\) would leave \(g_{\mathfrak p}\) linear, and every nonzero linear form vanishes on one of the three anchor directions. This proves the exceptional case.

**Sufficiency.** For degree \(d\) set
\[
     g_{\mathfrak p}=(M_q/D)\,H_{\mathfrak p},\qquad \deg H_{\mathfrak p}=d-q-1,
\]
choosing \(H_{\mathfrak p}\) nonvanishing at the three anchors. For \(q\ge3\), a power of \(X+tY\) for \(t\ne0,-1\) works. For \(q=2\), use \(1\), or products of \(X^2+XY+Y^2\) and \(X^3+XY^2+Y^3\). These give every degree except one. Lift the prescribed \(\overline{\pi G}\) simultaneously, coefficient by coefficient, using \(R^{-1}/\mathcal O_K=\bigoplus_{\mathfrak p\in S}\mathfrak p^{-1}\mathcal O_{K,\mathfrak p}/\mathcal O_{K,\mathfrak p}\), via CRT. Then \(D G\) has both properties. Outside \(S\), coefficients of \(G\) are integral; this proves the stated gcd ideal formula. No principal-prime or unramified-place assumption is needed.

**Small sharp witness.** For \(K=\mathbb Q\), \(S=\{2,3\}\), one obtains
\[
             F(X,Y)=XY(X-Y)(X^2+5XY+Y^2)/6 .
\]
The quadratic reduces at 2 to \(X^2+XY+Y^2\), and at 3 to \((X+Y)^2\). Degree four is impossible. For \(S=\{p\}\) the least-degree model is \(M_p/p\).

**Exact linear cost before the anchor-unit tests.** Fix \(d\ge3\). After imposing the mandatory factor \(D\), the coefficient residues for \(G\) at a selected place of residue size \(q\) have \(d-2\) dimensions. Demanding integrality on every primitive pair has codimension \(\min(d-2,q-2)\) in this residue space: there are \(q-2\) distinct nonanchor affine coordinates, and evaluation of polynomials of degree \(d-3\) has the indicated Vandermonde rank. Thus the index of the preimage lattice within all homogeneous \(G\) with coefficient ideal \(R^{-1}\) is \(\prod_{\mathfrak p\in S}q^{\min(d-2,q-2)}\). The final unit tests are open conditions on those residues and are not included in the lattice index. This separates the fixed-divisor bill from the nonvanishing bill.

## 3. Which route survives?

The one-point polynomial construction can be exactly correct at every place while failing to control height. Substituting \(S=\operatorname{supp}D(P)\) meets the multiplicity target, but a product-formula argument based only on \(|F(P)|\) sees the original factor \(D(P)\) again. Over \(\mathbb Q\), writing \(F=DG_0/\prod_{p\in S}p\) with \(G_0\) integral makes this explicit: for \(F(P)\ne0\), the inequality \(\Delta/\prod_{p\in S}p\le |F(P)|\) reduces to \(1\le|G_0(P)|\). The degree bound rules out getting a uniformly low-degree operator by this merging procedure, not by some other use of the local divisor or a non-polynomial construction. Using several homogeneous comparators in this class does not remove the local degree threshold: at each selected place some row must have a nonzero reduced numerator to realize loss one, and that row must vanish on the entire residue projective line.

A lower symbolic degree is possible if the *comparison point is independent*: \([P,P']\) has bidegree \((1,1)\). If the two reductions coincide, its quotient by \(\pi\) is integral. If \(P'\) is deeper in the same marked boundary than \(P\), then \(v([P,P'])=v(D(P))\) in local primitive frames: in the boundary coordinate the two terms have different valuations, so their difference has the smaller one. The degree saving comes with a global cost. For distinct rational \(P,P'\), in primitive coordinates, if this depth arrangement holds on the entire support of \(D(P)\), then
\[
                 2H(P)H(P')\ \ge\ |[P,P']|\ \ge\ |D(P)|.
\]
Here \(H(a:c)=\max(|a|,|c|)\). Thus simply replacing \(P^q\) by a small global *second rational point* cannot make this a cheap argument; a generic balanced triple would already demand \(H(P')\gg H(P)^2\). A genuine comparison space could instead retain the independent operator, its full finite-place modifications, and an archimedean norm different from the raw height of a companion point.

**Next discriminating test.** Work with a family of comparison sections, not another universal one-point polynomial. Construct a rank-two instance with (i) a single global integral structure and finite-place boundary loss measured on an actual nonzero minor, (ii) an independently normalized archimedean norm, and (iii) a strict gain after subtracting the index and nonvanishing costs. Compare the spectrum of that operation with the public theta-lift model on one small automorphic family; on the geometry side ask whether it descends through the Scholze comparison cover and survives the first positive-weight elliptic test. A formal choice of local Frobenius maps or repeating a local degree calculation does not pass this test.
