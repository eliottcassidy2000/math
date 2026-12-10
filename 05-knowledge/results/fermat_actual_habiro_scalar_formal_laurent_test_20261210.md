# Explicit Witt directions in the formal Laurent test of the Habiro scalar ring

Let \(R\) be the actual characteristic-\(p\) Habiro scalar ring. Introduce a **new formal variable** \(s\) and write \(t=s^{-1}\). The comparison \(R[t]\hookrightarrow R((s))\) is the usual algebraic test at formal infinity, not an identification of \(s\) with the analytic Habiro parameter. Without computing \(R\), the first relative Artin–Schreier module in both test rings can be computed exactly:
\[
 \boxed{\quad
 H^1_{\rm et}(\operatorname{Spec} R[t],\mathbf F_p)
 \;\simeq\;
 H^1_{\rm et}(\operatorname{Spec}R((s)),\mathbf F_p)
 \;\simeq\;
 R/(F-1)R\ \oplus\
 \bigoplus_{\substack{m\ge1\\p\nmid m}}R^{\rm perf}.
 \quad}
\]
Here \(R^{\rm perf}=\varinjlim(R\xrightarrow{F}R\xrightarrow{F}\cdots)\) is the direct-limit perfection, viewed additively; the formula allows \(R\) to be nonreduced or imperfect. By contrast \(R[[s]]\) has only the constant summand. If \(R\ne0\), the negative powers \(s^{-m}\) indexed by \(m\) prime to \(p\) give infinitely many independent marks not from the base chart. They have compatible Witt lifts of all depths.

## Calculation by exponent orbits

On an affine the [Artin–Schreier sequence](https://stacks.math.columbia.edu/tag/0A3J) identifies \(H^1(\mathbf F_p)\) with the additive quotient by \(F-1\). In \(R[t]\), each positive exponent belongs to a unique chain \(m,mp,mp^2,\ldots\) with \(p\nmid m\). The quotient on such a chain identifies \(a t^{mp^j}\) with \(a^p t^{mp^{j+1}}\), giving exactly the indicated direct limit, independent of the other exponent chains. The constant exponent gives \(R/(F-1)R\). In \(R((s))\) the negative exponents form exactly the same finite-support chains, while the new positive part is \(sR[[s]]\). On the positive part \(F-1\) is invertible with inverse \(f\mapsto-\sum_{j\ge0} f^{p^j}\): the powers converge \(s\)-adically and give a telescoping inverse. This proves both comparisons at level one.

The formal polynomial-to-Laurent pro-\(p\) equivalence itself is classical: [Katz, Proposition 1.4.2](https://www.numdam.org/item/10.5802/aif.1069.pdf#page=12) gives it for connected affine \(\mathbf F_p\)-schemes. The coefficient formula above makes its first character map explicit. For all \(p^n\) the character isomorphism also follows inductively from the coefficient sequences: the maps on \(H^0\) are isomorphisms when the rings are connected (as in Katz), \(H^2(\mathbf F_p)=0\) on these affines, and the recurrent \(H^1\) sequences are short exact. A chosen \(\mathbf F_p\)-basis of each \(R^{\rm perf}\) summand can be represented by terms \(a t^{mp^j}\). Their Teichmüller lifts in the Witt-vector Artin–Schreier sequence provide compatible basis lifts to all levels. In fact one can equivalently lift them noncanonically by the [stable scalar module theorem](fermat_actual_habiro_stable_witt_module_20261210.md). At the stable level the first direct sum becomes a completed direct sum on the lifted coordinate basis; no ordinary product of arbitrary Witt coefficients is asserted.

## An explicit detection-and-normal-generation consequence

For connected \(R\), the polynomial projection to the base has the section \(t=0\). Let \(G\to P\) be the resulting split map of maximal pro-\(p\) fundamental groups and \(N\) its kernel. In a split extension a continuous \(\mathbf F_p\)-character on \(N\) extends by zero on the section exactly when it is invariant under the base conjugation action. Therefore
\[
 \operatorname{Hom}_{\rm cont}(N,\mathbf F_p)^P
 \ \simeq\
 H^1(G,\mathbf F_p)/H^1(P,\mathbf F_p)
 \ \simeq\
 \bigoplus_{p\nmid m,\ m\ge1}R^{\rm perf}.
\]
If finitely many elements normally generated \(N\) in \(G\), evaluating on those elements would inject this invariant character space into a finite-dimensional vector space. Hence \(N\) is not finitely normally generated. Via Katz's isomorphism the same statement holds for the kernel of the formal Laurent test map to \(P\), without claiming that formal evaluation at \(s=0\) exists on \(R((s))\). The positive formal disk has no new Artin–Schreier directions at all. This locates exactly which side of the formal boundary supplies the independent directions, without evaluating any original arithmetic marking on \(R\).
