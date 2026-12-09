# Primitive-contact logarithmic lattices: a candidate boundary layer for absolute transport

**Proved here:** a canonical one-length enlargement of the pulled-back logarithmic tangent lattice for each contacted good prime, invariant under successive blowups of split boundary strata. Its determinant gives the precise once-per-prime Vojta truncation, not a separate subtraction for each component. The exact failure of plain ramified base change is conductor-shaped and bounded by the different. **Not proved:** a global short-wedge theorem, absolute shtuka descent, or Vojta/abc.

The question is drawn from the [primary arithmetic statements](https://alpo.ge/statements_only.tar.gz), in particular VojtaConjecture.lean (bounded-degree first-order discriminant and an all-degree version), and [Scholze's Frobenius-flow program](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85). The construction extends the repo's [one-dimensional arithmetic comparison atlas](../arithmetic_comparison_atlas_20261208/README.md), [local polarized boundary tests](../absolute_shtuka_integral_research_20261209/README.md), and [sharp polynomial comparator obstruction](../stepanov_projective_comparator_sharp_degree_20261209.md). It is not claimed to be Alpöge's or Scholze's definition. For log coordinates see [Kato's log structures](https://math.uchicago.edu/~drinfeld/p-adic_periods/Kato_log-structures.pdf); for the intended counting convention see [Vojta's truncated counting paper](https://arxiv.org/abs/math/9806171).

## 1. An object, not only the determinant identity

Let \(R\) be a discrete valuation ring with maximal ideal \(\mathfrak m\), fraction field \(F\), and residue field \(k\). Let \((\mathcal X,D)/R\) be smooth with a relative reduced split simple normal-crossings boundary near the special point of a section \(P\), whose generic point avoids \(D\). A split étale chart means the contacted branches have regular local relative coordinates \(x_1,\dots,x_s\) among a relative coordinate system, and the boundary equation there is a unit times their product. Set
\[
 E=P^*T_{\mathcal X/R},\quad L=P^*T_{\mathcal X/R}(-\log D)\subset E,\quad
 m_i=\operatorname{ord}_R x_i(P)>0.
\]
The map \(L\to E\) is injective because it becomes an isomorphism generically and \(L\) is torsion-free. Relative logarithmic tangent means the vector fields preserving the ideals of each individual boundary component. In these coordinates the inclusion is diagonal with entries \(x_i(P)\) and ones, and the kernel of \(L/\mathfrak mL\to E/\mathfrak mE\) has canonical log-normal basis \(e_i=x_i\partial_{x_i}\) for the contacted branches. Changes of each equation by a unit leave this basis unchanged in the kernel: the log derivative of any regular unit along a normal-log vector is zero at the special point. The contacted components may be permuted without changing any of the following.

If there is positive contact, take the gcd \(g=\gcd_i m_i\), and define
\[
 \ell_P=k\cdot\sum_i (m_i/g)e_i\ \subset L/\mathfrak mL .
\]
Reducing the coefficients modulo the residue characteristic never kills the vector because its integer coordinates are primitive. The choice must be made **before** reduction; all \(m_i\) may themselves be divisible by that characteristic. Let \(\widetilde\ell_P\subset L\) be the inverse image of the line and put
\[
 L_P^+=\mathfrak m^{-1}\widetilde\ell_P\subset E_F .
\]
For no contact, or a finite place intentionally put in the omitted set \(S\), use \(L_P^+=L\).

Then \(L\subset L_P^+\subset E\). The second inclusion is because \(\widetilde\ell_P\) maps into \(\mathfrak m E\). When the line is nonzero, \(L_P^+/L=\ell_P\otimes_k(\mathfrak m^{-1}/R)\) has length one. Thus, before omitting a contact,
\[
 \operatorname{length}(E/L_P^+)=\sum_i m_i-1.
\]
At a prime with two branches, dividing each branch separately would remove two lengths. This construction removes only one, since the base section has one primitive valuation direction, not two independent ones.

## 2. Why the primitive ray is forced by refinements

Blow up an intersection of two boundary components in the special point chart, and take the chart of the blow-up reached by the section. For \(m_i\ge m_j>0\), it has coordinates \(x_j\) and \(x_i/x_j\), with valuations \((m_j,m_i-m_j)\). When the second valuation is zero it is a regular unit and contributes no normal-log coordinate. The new reduced total boundary is used. On log differentials the coordinate change is the unimodular change \(d\log(x_i/x_j)=d\log x_i-d\log x_j\); where the ratio is a unit, this form is a unit times its ordinary differential. The two pulled-back log tangent lattices identify, and their normal-log vectors transform by the corresponding valuation transformation. In particular the line \(\ell_P\) and the enlargement identify. The same argument with more charts proves invariance under any sequence of such blowups; it does not require ordinary tangent lattices on the two models to identify.

Conversely there is only one elementary enlargement rule that is compatible with these comparisons and has the single-branch normalization (enlarge along that branch). Repeatedly apply the two-coordinate blowup to two positive valuations. The sum of the positive valuations drops at least one at each step, and their gcd stays unchanged. Eventually the section meets one boundary component to depth precisely \(g\). Transport its unique normal-log enlargement back along the unimodular comparisons. This is the primitive ray above. For example contact \((6,10)\) becomes \((6,4),(2,4),(2,2),(2,0)\); the direction initially used is \((3,5)\), even in residue characteristic two where reducing \((6,10)\) would have failed.

## 3. Discriminant as the failure of commuting with ramified pullback

Let \(R'/R\) be a finite extension of DVRs with ramification index \(e\). It multiplies all \(m_i\) by \(e\) and preserves the primitive contact direction by residue extension. Choose a basis of \(L\) whose first vector \(v\) reduces to that line. Then
\[
 \begin{split}
 L^+_P\otimes R'&=R'\pi_{R'}^{-e}v\ \oplus\ \text{unchanged basis directions},\\
 L^+_{P_{R'}}&=R'\pi_{R'}^{-1}v\ \oplus\ \text{unchanged basis directions}.
 \end{split}
\]
Here units relating uniformizers are immaterial. Thus at a charged contact the division by one length **does not** commute with raw ramified base change. The larger first lattice modulo the second has length exactly \(e-1\), and is a cyclic \(R'\)-module; at no-contact and omitted places the length is zero. The intermediate ordinary tangent contains both, as the first is a flat pullback of a sublattice. The exact costs compose by \(e_2(e_1-1)+(e_2-1)=e_1e_2-1\). The different has exponent at least \(e-1\), with equality in tame ramification for these number-field DVRs. Hence the sum of these lengths weighted by \(\log N\mathfrak P\) and divided by the absolute degree is bounded by the normalized log norm of the relative different, with equality if ramification is tame and all ramified primes are charged contacts. One can therefore descend the unmodified marked lattice and **then** enlarge, or carry this defect with a transition map; one cannot demand exact equality for the enlarged lattice under every ramified base change.

## 4. Global degree readout and what would actually prove something

For a projective smooth generic pair over a number field choose an integral model, put its finitely many unhandled primes in \(S\), and make the modifications on its good-prime lattices outside \(S\). Choose the adelic determinant metric realizing the chosen height of \(K_X+D\); the archimedean metric comes from the determinant of log tangent, not the bare contact ray. With compatible integral height normalizations the determinant of the original log tangent lattice has normalized degree \(-h_{K_X+D}(P)\). Each outside contact adds exactly \(\log N\mathfrak p/[F:\mathbb Q]\) to that degree. Thus for the modified bundle
\[
 -\widehat{\deg}\,\det L_P^+=h_{K_X+D}(P)-N_{D,S}^{(1)}(P).
\]
This equality is exact for the stated local models and metrics (other fixed height normalizations introduce bounded changes). The sign matches the archive's truncated Vojta inequality; error constants at deliberately omitted or bad places still have to be tracked. In dimension one this is the short tangent formulation. For \((\mathbf P^1,\{0,1,\infty\})\) over \(\mathbb Q\) the right hand side for a coprime positive \(a+b=c\) is \(\log c-\log\operatorname{rad}(abc)\), with the usual metrics. In higher rank the determinant comparison requires a nonzero wedge (or an independent volume argument); exhibiting one short section or finding local short minors in incompatible frames is insufficient.

The next independent test is to produce a **single nonzero global integral wedge** of these corrected lattices with archimedean norm controlled by an explicit \(\varepsilon h_A\), discriminant, and data-dependent error, outside a computably specified exceptional locus. Neither the determinant identity nor lattice enlargement provides the bound. The [sharp comparator degree](../stepanov_projective_comparator_sharp_degree_20261209.md) already rules out one cheap gluing strategy; the new comparison says what low-degree chart changes really preserve and what needs to be paid at a ramified transition. A shared definition must also retain actual mixed extension data and positive spectral descent; see the companion reconstruction ledger.
