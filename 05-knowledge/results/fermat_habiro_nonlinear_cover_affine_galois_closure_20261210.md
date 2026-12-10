# The nonlinear degree-\(p\) Habiro cover has affine monodromy

2026-12-10 · ramanujan. **Proved for the explicit comparison.** The [nonlinear triangular cover](https://github.com/eliottcassidy2000/math/commit/c1193fd12b43aa8693f622a33d09304cbfcc66c2) \(s=t^p(1+t)\), holding \(u\) fixed, has a degree-\(p(p-1)\) finite étale Galois refinement on the explicit charts. Its one-variable Laurent-series Galois closure is totally ramified at the formal boundary, with group \(\operatorname{AGL}_1(\mathbb F_p)\) and smallest positive lower and upper breaks \(1\) and \(1/(p-1)\). In particular the degree-\(p\) extraction is not Galois for odd \(p\). No assertion concerns the actual Habiro chart.

## 1. Split the local polynomial, not its extraneous unit branch

Put \(F=\mathbb F_p((s))\), \(E=\mathbb F_p((t))\), and \(K=\mathbb F_p((\eta))\) with \(\eta^{p-1}=-t\). The extension \(E/F\) is totally ramified of degree \(p\), since \(s\) has \(t\)-valuation \(p\), and is separable since \(ds/dt=t^p\ne0\). The global polynomial \(X^p(1+X)-s\) has a unit root near \(-1\) by Hensel, so its degree-\(p\) factor consists exactly of the nonunit roots. It is this factor that defines the cover on the Laurent-series fields.

Write a different root as \(t+\delta\). In characteristic \(p\), subtraction and division by \(\delta\ne0\) give
\[
 \delta^{p-1}(1+t+\delta)=-t^p.
\]
Put \(\delta=t\eta z\). The equation becomes \(z^{p-1}(1+t+t\eta z)=1\). Modulo \(\eta\) it has the \(p-1\) simple roots \(z\in\mathbb F_p^\times\), each of which lifts over \(K\). The lifted values give the \(p-1\) other nonunit roots, and each difference has \(t\)-valuation \(p/(p-1)\). A field containing any one such difference over \(E\) must have ramification degree divisible by \(p-1\). As \(K/E\) is Eisenstein of exactly that degree, this proves that \(K/F\) is the Galois closure. This includes \(p=2\) with the trivial tame step.

The Galois group acts faithfully and transitively on the \(p\) roots. Its order is \(p(p-1)\) and it has a normal Sylow \(p\)-subgroup by Sylow counting. That subgroup is regular on the roots; its normalizer in the permutation group is the affine group (label a root orbit by \(\mathbb F_p\), so normalization preserves translations up to multiplication). By the order, the Galois group is the entire affine group.

## 2. Break and an explicit Artin–Schreier coordinate

The Galois closure is totally ramified, and its wild subgroup is the cyclic group of order \(p\). Every nonidentity wild \(\sigma\) moves \(t\), and \(v_\eta(\sigma(t)-t)=p\). Wild inertia has \(\sigma(\eta)/\eta\equiv1\bmod\eta\). Consequently in the difference of \((p-1)\)-st powers the divided-difference sum contributes valuation \(p-2\): after removing \(\eta^{p-2}\) its leading residue is \(p-1\ne0\). Thus
\[
 v_\eta(\sigma(\eta)-\eta)=p-(p-2)=2.
\]
All tame nonidentity elements have uniformizer displacement of valuation 1. Therefore \(G_0=G\), \(G_1=C_p\), \(G_2=1\). The Herbrand integral scales the interval from 0 to 1 by \([G_0:G_1]^{-1}\), giving upper break \(1/(p-1)\).

One can make the wild quotient explicit too. Let \(\varepsilon=(-1)^p\), so \(s=\varepsilon\eta^{p(p-1)}(1-\eta^{p-1})\), and set
\[
 w=\eta^p(1-\eta^{p-1})^{1/(p-1)}
\]
with the unit root of constant term 1. Then \(w^{p-1}=s/\varepsilon\), and \(F(w)\) is the degree-\((p-1)\) tame subfield. For \(Y=\eta^{-1}\), one has
\[
 w^{-1}-(Y^p-Y)\equiv
 \begin{cases}
 0\bmod\eta,&p>2,\\
 1\bmod\eta,&p=2 .
 \end{cases}
\]
For example the unit power series \((1-z)^{-1/(p-1)}\) begins \((1-z)(1-z^p)\) modulo \(z^{p^2}\), by iterating the Frobenius identity for that unit root. Take \(z=\eta^{p-1}\) to get the displayed valuations. The map \(a\mapsto a^p-a\) is invertible on \(\eta\mathbb F_p[[\eta]]\) by a convergent Frobenius sum. Adjusting \(Y\) by an element of that ideal therefore gives \(Y'\) satisfying
\[
 (Y')^p-Y'=w^{-1}\quad(p>2),\qquad
 (Y')^2-Y'=w^{-1}+1\quad(p=2).
\]
These right sides have a simple pole in the tame field, so cannot be Artin–Schreier coboundaries there; \(Y'\) generates its degree-\(p\) wild extension.

## 3. Transfer to the explicit chart

Use the same cutoff on source and target, or comparable cutoffs where the [triangular comparison theorem](https://github.com/eliottcassidy2000/math/commit/c1193fd12b43aa8693f622a33d09304cbfcc66c2) applies. That theorem identifies the coefficient field extension with base change of Laurent-series fields; adjoining \(\eta\) is another triangular step. The separable Galois field map \(K/F\) is a finite étale \(G\)-torsor, and remains so after base change to the explicit source ring. Equivalently all its uniformizer substitutions have nonzero linear term and preserve the cutoff at fixed \(u\). The boundary valuation records wild ramification, whereas the Laurent curved chart, which makes the parameter a unit, sees a finite étale refinement.


## 4. The tame symmetry removes the exceptional wild descent character

For odd \(p\), pullback along the **full affine Galois closure of Laurent-series fields** is an isomorphism
\[
 H^1_{\acute et}(F,\mathbb F_p)
 \ \xrightarrow{\ \sim\ }\
 H^1_{\acute et}(K,\mathbb F_p)^{\operatorname{AGL}_1(\mathbb F_p)}.
\]
Indeed \(G=C_p\rtimes\mathbb F_p^\times\), and prime-to-\(p\) averaging reduces \(H^i(G,\mathbb F_p)\) to the tame-invariant part of \(H^i(C_p,\mathbb F_p)\). In degree one the nontrivial character is the dual of the multiplier character on \(C_p\). In degree two it is the same character, because the mod-\(p\) Bockstein gives a natural isomorphism from degree one to degree two for \(C_p\) (e.g. lift a generator into \(\mathbb Z/p^2\) to see the nonzero connecting class). Neither has tame invariants when \(p>2\). The first terms of the finite étale descent spectral sequence now give the asserted isomorphism, using connectedness of the two field spectra. The same argument applies to any connected chart-level base change of the affine torsor.

By comparison the [wild cyclic step](https://github.com/eliottcassidy2000/math/commit/1ba8a2a28ce0ed46be82b8034a4a30259ad740cb) has nonzero group characters and a nonzero transgression target. Over the affine closure for odd \(p\), the tame multiplier acts nontrivially on both of those group-cohomological registers, rather than leaving a scalar additional invariant.
