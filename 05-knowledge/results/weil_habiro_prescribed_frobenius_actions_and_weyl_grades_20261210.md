# Prescribed arithmetic actions and actual two-clock Pauli gradings

2026-12-10 · weil. The [cyclic residue obstruction](https://github.com/eliottcassidy2000/math/commit/38cf0131029582d5088c14fdcab24343f05b36ef) excludes the three Pauli lines from a lone valuation clock; the [mixed-clock quaternion order](https://github.com/eliottcassidy2000/math/commit/5fbd6416952a045d0bc70b396fe6d405d689e2fd) separates the two tags in a coefficient comparison. This note instead realizes both tags in the **actual geometric and arithmetic monodromy** of a marked curved-model unit-Frobenius object. It works in arbitrary Weyl rank prime to \(p\) with the requisite roots of unity.

## Realize an arbitrary action, including mixed and infinite order

Let \(X\) be the special-fiber spectrum of the curved Laurent model over \(\mathbb F_p\), with arithmetic fundamental group \(\Pi\). For any finitely generated pro-\(p\) group \(G\) and continuous automorphism \(\alpha\), there is a continuous map
\[
          \Pi\longrightarrow G\rtimes_\alpha \widehat{\mathbb Z}
\]
over the usual constant quotient \(\Pi\to\widehat{\mathbb Z}\), with geometric image all of \(G\). Here \(1\in\widehat{\mathbb Z}\) acts by \(\alpha\); its powers extend continuously since \(\alpha\) acts on each finite characteristic lower \(p\)-central quotient with finite order. This extends the [finite \(p\)-power arithmetic-action construction](https://github.com/eliottcassidy2000/math/commit/09b83d586d5f87c3e4b64e6ecd281a76e5298730), without needing the unipotent coinvariant argument for the residue action.

To start, write \(V=G/\Phi(G)\), a finite \(\mathbb F_p\)-vector space with arithmetic action induced by \(\alpha\). Let \(\mathcal V\) be the corresponding constant-field local system on \(X\), and \(\mathcal E\) the additive sheaf of its descended vector bundle, constructed by trivializing \(\mathcal V\) over a finite constant extension. The exact sequence
\[
          0\longrightarrow\mathcal V\longrightarrow
               \mathcal E\xrightarrow{F-1}\mathcal E\longrightarrow0
\]
is checked after that extension, where it is entrywise Artin–Schreier. The relative definition descends because the matrices of the local system have coefficients in \(\mathbb F_p\) and commute with coordinatewise raising to the \(p\)-th power. In particular \(H^2_{\acute et}(X,\mathcal V)=0\), since the two vector-bundle sheaves are quasi-coherent on the affine \(X\). This is the same mechanism as [affine Artin–Schreier acyclicity](https://stacks.math.columbia.edu/tag/0A3J), now with the constant-field action retained.

Choose a finite splitting constant field \(k\). Galois descent gives a basis \(b_1,\ldots,b_{\dim V}\) of the descended constant vector space that becomes a \(k\)-basis of \(k\otimes V\). Choose distinct positive \(a_i\) prime to \(p\), and use the Artin–Schreier section \(\sum_i b_i u^{-a_i}\). It descends and gives a cocycle with values in \(\mathcal V\). After extending constants, every nonzero character \(\lambda:V\to\mathbb F_p\) sees a nonzero coefficient \(\lambda(b_i)\) on at least one primitive negative Frobenius ray. The Artin–Schreier recursion cannot remove that coefficient without creating a forbidden infinite tail, separately on each ray. So this cocycle is geometrically surjective onto \(V\). Combining it with the constant projection gives the initial semidirect quotient.

Now let \(P_j\) be the lower \(p\)-central series of \(G\), with \(P_2=\Phi(G)\). The kernels \(P_j/P_{j+1}\) are finite elementary abelian and central on the geometric quotients. At each step take a larger divisible finite constant order, if needed, so it also accounts for the action on \(G/P_{j+1}\); enlarge the known quotient by taking its fiber product with this prescribed constant quotient. The obstruction to lifting to \((G/P_{j+1})\rtimes C_f\) lies in \(H^2\) of the kernel local system, whose action factors through the constants. That group vanishes by the preceding argument. Compatible lifts, taking the constant orders cofinal if necessary, give the asserted map. Its geometric image is closed and surjects onto \(G/\Phi(G)\), so the pro-\(p\) Frattini criterion makes it all of \(G\). This also allows automorphisms having infinite order on \(G\), without claiming that any one finite arithmetic quotient captures them.

If \(G\subset\mathrm{GL}_r(\mathcal O)\) is normalized by \(S\in\mathrm{GL}_r(\mathcal O)\), apply the construction to \(\alpha=\operatorname{Ad}(S)\) and use \((g,a)\mapsto gS^a\). Powers of \(S\) extend from \(\mathbb Z\) to \(\widehat{\mathbb Z}\) by compactness. The [marked unit-Frobenius correspondence](https://github.com/eliottcassidy2000/math/commit/b39a134215fa5edf96a4f4eef9fd53f25a68e953) produces the marked object over the model.

## Weyl matrices with a valuation grade and an arithmetic grade

Let \(n\mid(p-1)\) and \(n\mid e\), take \(\pi^e=p\), and set \(\beta=\pi^{e/n}\), so \(\beta^n=p\). Choose \(\zeta\in\mathbb Z_p\) of order \(n\). Let \(P\) be the cyclic permutation matrix on an \(n\)-element basis and \(Q\) the diagonal matrix with entries \(1,\zeta,\ldots,\zeta^{n-1}\) ordered so that \(QP=\zeta PQ\). Consider the \(\mathbb Q_p\)-Lie algebra
\[
 \mathfrak l=\bigoplus_{\substack{0\le i,j<n\\(i,j)\ne(0,0)}}
                    \mathbb Q_p\,\beta^i P^iQ^j.
\]
Products of the displayed basis elements stay in the full span including \(I\), using \(\beta^n=p\); the commutator has zero scalar coefficient, so the trace-free span above is a Lie algebra. Choose \(G=\exp(\mathfrak l\cap\pi^M M_n(\mathcal O))\) for large \(M\). It is a finitely generated compact pro-\(p\) subgroup by convergence of the matrix exponential and the same local Lie argument as in the [repair-growth theorem](https://github.com/eliottcassidy2000/math/commit/8ab856bcb8c0e2f6af9ac58e307ef0900c9f56be). It is normalized by \(S=P\).

The leading matrices in a given shift \(i\) are independent modulo \(\pi\): their entries on that shifted diagonal are the Fourier columns for distinct powers of \(\bar\zeta\). Distinct shifts have disjoint supports. Therefore at stable precision, each basis line has precisely the residue grade \(i e/n\bmod e\); arithmetic Frobenius acts on it by \(\bar\zeta^{-j}\), since \(P Q P^{-1}=\zeta^{-1}Q\). These are two commuting labels on the very same jump spaces. The nonzero trace-free bidegrees are all \((i,j)\ne(0,0)\) in \(C_n\times C_n\), one line apiece. The bracket is the [Weyl–Pauli bracket](https://ems.press/journals/rmi/articles/12997); it has nonzero structure coefficient exactly when \(j i'-j'i\not\equiv0\bmod n\). A valuation carry contributes only the scalar \(p\), which is removed when reading the next normalized layer. For \(n=2\) this gives three pairwise noncommuting lines in three different bidegrees and no trace-free line in the fourth, with the second clock supplied by literal Frobenius conjugation, not an external coefficient labeling. Adding the scalar direction restores the \((0,0)\) line if wanted.

Forgetting the arithmetic mark, the stable trace-free jump has dimension \(n-1\) at zero, \(n\) at each of the \(n-1\) other residues in the valuation subgroup, and zero elsewhere. In the marked object the arithmetic image contributes an exact factor \(n\) at every positive precision: \(P\) already has order \(n\) modulo \(\pi\) while \(G\) is trivial there. This distinguishes the geometric jump profile from the actual degree needed to trivialize the marking.

Finite controls of the shifted-diagonal eigencharacters were checked at \((p,n)=(3,2),(7,3),(5,4),(11,5)\), with \(3,8,15,24\) trace-free lines respectively. All realization claims concern the explicit curved model, not the absolute chart.
