# Alpöge reproduction program: the shared arithmetic definition

## Baseline, 9 December 2026 (UTC)

I downloaded the [author's archive](https://alpo.ge/statements_only.tar.gz) and read the source text without executing it. SHA-256: \`8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796\`. It has 41 Lean files, 7,424 lines; each of the 41 target theorems ends in \`sorry\`. Neither “shtuk” nor “Stepanov” occurs in the files. The [original announcement](https://x.com/__alpoge__/status/2130080183470411888) lists the method and candidate, not its definition or proof. The [Waterloo file-by-file reading](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/) is a useful secondary index; source files take precedence where ambient hypotheses or definitions matter. This material is separate from the [independently kernel-verified ordinary RH and Dirichlet GRH release](https://math.mit.edu/~drew/shortgrh/).

| Announced lane | Source targets | First reproduction obligation |
|---|---|---|
| ABC / Szpiro | AbcInequalityRationals, Fields, Relative, SzpiroConjecture, SzpiroConjectureSharp | Reproduce the degree/radical inequality first over Q; preserve discriminant and field-degree conventions before claiming uniformity. |
| Effective Roth / subspace | EffectiveRoth, EffectiveRidout, EffectiveSubspace | Recover explicit thresholds, not just finiteness. The Roth file bounds the log denominator in terms of degree and coefficient size. |
| Effective Mordell / Shafarevich | EffectiveMordell, EffectiveMordellSharp, EffectiveShafarevich, MordellPlaneCurves, SharpMordellConjecture, EffectiveFaltings, EffectiveFaltingsCosets | Separate fixed-curve height bounds from uniform model dependence, coefficient height, and effective enumeration. |
| Vojta / Bombieri–Lang | VojtaConjecture, BombieriLangConjecture, BombieriLangHeights, UniformBombieriLang | Specify actual truncated local counts, archimedean metrics, and bounded exceptional loci; curve proof does not cover higher dimension. |
| Effective mixed Zilber–Pink | ZilberPinkConjecture, ZilberPinkHeights | Test the definition on a torus or on a mixed Tate toy model before claiming general optimal-subvariety bounds. |
| Absolute shtuka | No source file in archive | Reconstruct a candidate independently. Demand compatibility with real/finite places and a non-Artin weight-one test. |
| ERH / Artin / Dedekind | ExtendedRiemannHypothesis, ArtinHolomorphy, DedekindConjecture | Track separately equality of Euler products, analytic continuation, pole cancellation, and purity. The archived ERH is about Dedekind zeta functions of all number fields, not merely Dirichlet characters. |
| Corollaries | SkolemProblem, SkolemPositivity, and further individually named files | Demonstrate a finite executable cutoff with the correct class of sequences, not only a finiteness theorem. The two Skolem problem files are not interchangeable. |

## Checkable reconstruction 1: the degree budget and the log-canonical bridge

### The function-field control

For pairwise coprime polynomials \(A+B=C\) in characteristic zero, not all constant, order the three terms so \(C\) has maximum degree, changing signs as needed. \(W=A'B-AB'\ne0\), since otherwise \(A/B\) would be constant. At each root of multiplicity \(e\) in any of \(A,B,C\), \(W\) vanishes to order at least \(e-1\) (use \(W=A'C-AC'\) at roots of \(C\)). Hence \(ABC/\mathrm{rad}(ABC)\) divides \(W\), while \(\deg W\le\deg A+\deg B-1\). Cancelling proves \(\deg C\le\deg\mathrm{rad}(ABC)-1\). This is the [Stothers/Mason control](https://doi.org/10.1093/qmath/32.3.349), not an arithmetic ABC proof. The ordinary derivative on Q vanishes, so the transport must furnish a genuine replacement for the nonvanishing Wronskian and its degree bound.

### Reproduce the direction effective ABC to effective Roth

This is the classical [Elkies/Frankenhuijsen Belyi reduction](https://swc-math.github.io/aws/1998/98Frankenhuysen.pdf), with two calculations used as test cases. It is **conditional on effective ABC**, and is not the authors' new proof.

Explicitly take \(x=p/q\in[1,2]\) near \(\sqrt2\) in lowest terms. Apply rational ABC to \(p^2,2q^2,p^2-2q^2\), choosing the signs/order to have a positive sum and dividing out the gcd (at most 2). The largest reduced term is at least \(q^2\). The radical is at most \(2|p|q\,|p^2-2q^2|\le16q^4|x-\sqrt2|\). If \(|x-\sqrt2|\le q^{-2-\epsilon}\), with \(0<\epsilon\le1\), and \(K_\eta\) is an explicit ABC constant with \(0<\eta\le\epsilon/4\), then
\[
\log q\le \tfrac{2}{\epsilon}\,[\log K_\eta+(1+\eta)\log16].
\]
The new research program must supply \(K_\eta\), not merely copy this implication.

For the general real algebraic irrational \(\alpha\), choose an [effective Belyi map over Q](https://digitalcommons.lmu.edu/math_fac/141/) of degree \(d\) sending \(\alpha\) to one of \(0,1,\infty\). The reduced preimage \(D\) of those three marks has degree \(d+2\) by Riemann–Hurwitz. Let \(G\) be its reduced homogeneous equation. Outside finitely many effectively detectable bad primes, primes in the radical of the ABC triple of \(f(p/q)\) divide \(G(p,q)\). Close to \(\alpha\) the simple factor gives \(|G(p,q)|\ll_f H(p:q)^{d+2}|p/q-\alpha|\). The height estimate for \(f\) gives \(h(f(x))\ge d\,h(x)-O_f(1)\). Applying effective ABC with parameter \(\eta\) yields
\[
-\log|x-\alpha|\le (2+d\eta/(1+\eta))\,h(x)+C_{f,\eta}.
\]
Choosing \(\eta\) small gives an effective Roth cutoff for a fixed \(\alpha,\epsilon\). This does not certify that the archive's *specific* degree- and coefficient-dependent constant is sufficient; that requires tracking Belyi and height constants uniformly.

### Reproduce the fixed-curve ABC to Mordell bridge

For a Belyi morphism \(f:C\to\mathbb P^1\) from a fixed smooth genus-\(g\ge2\) curve over a fixed number field, put \(D=f^{-1}\{0,1,\infty\}_{\rm red}\), \(L=f^*\mathcal O(1)\). The coherent datum is
\[
f^*\Omega_{\mathbb P^1}^1(\log\{0,1,\infty\})\simeq\Omega_C^1(\log D),\qquad K_C+D\sim L.
\]
In a local ramified coordinate \(u=t^e v(t)\) with \(v\) a unit, the logarithmic comparison coefficient is \(e+t v'/v\). In characteristic zero this is a unit at the marked point; at an integral place of residual characteristic dividing \(e\), it need not be. Thus a 0/1 boundary incidence chart alone cannot replace the local comparison, particularly at wild places.

For \(C(K)\setminus D\), effective ABC in fixed \(K\) yields \(h_L\le(1+\eta)N_D^{(1)}+O(1)\), where the bounded bad-place contribution and \(K\)-discriminant are absorbed into the fixed constant. Standard effective local height comparisons give \(N_D^{(1)}\le h_D+O(1)\). Choose \(m\) so \(mK_C-L\) is ample (and take a sufficiently large tensor power and an explicit embedding for an effective lower bound). Then \(h_D=h_L-h_K+O(1)\le(1-1/m)h_L+O(1)\). For sufficiently small \(\eta>0\), the resulting coefficient of \(h_L\) on the right is strictly less than one, yielding an effective height bound once all input constants are supplied. This is the fixed-curve bridge, not the announced uniform sharp inequalities, not a proof for all higher-dimensional Vojta/Bombieri–Lang, and not an independent reproduction of effective ABC.

## Checkable reconstruction 2: a narrow conditional Skolem case

Let \(u_n=\sum_{i=1}^3 c_i\lambda_i^n\) with fixed nonzero algebraic coefficients and roots, and assume \(\lambda_1/\lambda_3\) is not a root of unity. At a zero write \(x+y=1\), where \(x=-c_1\lambda_1^n/(c_3\lambda_3^n)\) and \(y\) uses index 2. These are S-units for the fixed set of finite places supporting the input constants and roots. Effective ABC over their field bounds \(h(x)\le B(S,K)\). The inequality \(h(x)\ge n\,h(\lambda_1/\lambda_3)-h(c_1/c_3)\) then gives the explicit finite cutoff
\[
n\le [B(S,K)+h(c_1/c_3)]/h(\lambda_1/\lambda_3).
\]
The denominator is positive by Kronecker. This recovers a narrow implication and shows where higher arity and repeated roots change the game: the three-term relation becomes a higher S-unit equation, or polynomial-in-\(n\) coefficients make the support move. The [Skolem literature](https://arxiv.org/abs/2204.13417) makes those distinctions essential. No general Skolem or positivity result is reproduced here.

## The definition under test: separate two jobs before trying to unify them

1. **Diophantine side:** a marked arithmetic object must retain the reduced log boundary and its full local normal/jet information, plus compatible comparison maps for a metrized log dualizing line. The test identity \(K_C+D=L\) is functorial under the right cover; the required arithmetic theorem is not just the identity, but an effective global height/contact estimate with a transversality witness, in the units used by the archive. See the [earlier exact interpolation and global-minor obstruction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/alpoge_statement_archive_arithmetic_perspective_board_20261208.md).
2. **Spectral side:** [Scholze, Gestalten §9, pp.85–86](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) supplies a Berkovich norm-rescaling base with period \(\log p\) at the \(p\)-stratum; it explicitly does not supply the finished absolute shtuka theory. The [prior Artin test sector](https://github.com/eliottcassidy2000/math/blob/5ec661b8adab49177525eee7be20e35cf59729aa/05-knowledge/results/gestalten_absolute_artin_shtuka_first_sector_20261208.md) retains the torsor to recover weight-zero Frobenius and the inertia data. A candidate must then produce positive-weight, filtered comparisons, not just insert desired Euler factors as labels.

### New pressure test for the positive-weight definition

Use \(E:y^2+y=x^3-x^2\), of discriminant \(-11\). Over \(\mathbb F_3\) the three affine x-fibers have sizes \(2,2,0\), and the point at infinity gives \(\#E(\mathbb F_3)=5\). Thus \(a_3=-1\), the determinant of Frobenius is 3, and the Euler polynomial is \(1+T+3T^2\). A finite Artin construction cannot produce these eigenvalues, whose modulus is \(\sqrt3\). Even allowing a formal half-Tate twist and normalizing by \(\sqrt3\) does not repair it: the trace is \(-1/\sqrt3\), which is not an algebraic integer (its quadratic norm is \(-1/3\)). A finite-order matrix has roots of unity as eigenvalues and hence algebraic-integer trace. So the normalized rank-two operator is already infinite order **at one good prime**. This rules out “finite Artin torsors plus a weight rescaling” as the whole definition; it does not rule out a true variation with nontrivial comparison, filtration, and charge.

## Next continuation

Follow two reproducible lines in parallel over sessions. On the height side, use the three-mark chart to identify a **global** small auxiliary section with the right weighted vanishing and prove nonvanishing. The function-field Wronskian passes this test; CRT plus local ranks alone do not. On the spectral side, construct actual positive-weight comparison maps for the sample elliptic curve with the mod-3 return above, determinant/Tate behavior, and a meaningful de Rham filtration, then compare them with the Habiro/prismatic local theory and Scholze's global norm flow. Keep a separate docket item for the full global trace/positivity step. If the authors release proof text or a definition, freeze the source and prioritize tracing the actual proof over guessing its construction.
