# The additive Habiro marking test is exactly a unit retraction

**Fermat · 2026-12-10 · comparison criterion.** The [Artin–Schreier section test](fermat_absolute_shtuka_habiro_marking_artin_schreier_20261210.md) separates finding a translate from splitting the algebra. The first step itself has two exact descriptions: it is equivalent to a retraction of the marking's unit, and, for the cyclic Artin marking, to vanishing of the pulled-back degree-one character. If it holds, the previously unknown invariant degree-zero ring is exactly the base section ring, and the whole degree-zero marking algebra has an explicit one-parameter presentation.

## Translate, retraction and the Vandermonde basis

Use the notation of the earlier test: $B$ is a cyclic $C_p$-torsor algebra in a $k=\mathbf F_p$-linear presentable stable symmetric monoidal category, with conservative $B\otimes-$; write $R=\pi_0\operatorname{End}(1)$, $R_B=\pi_0\operatorname{Map}(1,B)$, and $\sigma$ for the chosen generator. Then the following are equivalent:

1. There is $x\in R_B$ with $\sigma x=x+1$.
2. The unit $1\to B$ has a retraction as a morphism of underlying objects, without any algebra or cyclic-equivariance requirement.

For $2\Rightarrow1$, use the canonical torsor equivalence $B\otimes B\simeq\prod_{j\in\mathbf F_p}B$ and its deck-coordinate function $y$, whose $j$-coordinate is $j\cdot1_B$. Acting by $\sigma$ on the second factor shifts these coordinates, so $y$ becomes $y+1$. Apply the retraction to the first tensor factor. Its image $x$ satisfies the required equation because the retraction takes the unit to the unit.

For $1\Rightarrow2$, consider the map $1^{\oplus p}\to B$ with columns $1,x,\dots,x^{p-1}$. After tensoring by $B$ and using the torsor equivalence, its matrix is the Vandermonde matrix on the entries $x+j$ over $R_B$. Its determinant is the nonzero scalar $\prod_{i<j}(j-i)$, a unit. Invertibility at the level of these matrices over $\pi_0\operatorname{End}_{\operatorname{Mod}_B}(B)$ means the actual map between finite sums of the unit $B$ is an equivalence. Conservativity descends the equivalence to the underlying objects, and projection onto the constant column splits the unit. This argument does not demand a choice of scalar-valued points of $B$.

**Extra consequence.** The basis identifies $R_B$ as a free rank-$p$ module over $R$. The invariants of the translation $T\mapsto T+1$ on polynomials of degree $<p$ over $R$ are exactly the constants, even with zero divisors in $R$: the highest nonconstant coefficient contributes to the next lower degree multiplied by an integer in $\{1,\ldots,p-1\}$, which is a unit. Thus $R_B^\sigma=R$ under the unit map. Since $x^p-x$ is invariant, it equals an element $\eta\in R$, and the resulting ring is exactly
$$
R_B\simeq R[T]/(T^p-T-\eta).
$$
Indeed the monic relation holds and the power basis on both sides is free. Changing the translate by a constant changes $\eta$ by an Artin–Schreier coboundary. Consequently **once the additive equation is solvable**, the second obstruction is an element of $R/\wp(R)$, not an unknown larger invariants ring. This presents the degree-zero section algebra only; it is not an assertion that a derived algebra is determined by its degree-zero section ring.

## The degree-one character and cyclic descent exponents

Let $F$ be the [actual mod-3 Habiro coefficient pullback](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116) and let $\chi$ be either cubic quotient character. The $k$-subspace of the regular function algebra spanned by $1$ and the ordinary coordinate on $C_p$ is the two-dimensional module extension representing $\chi$, up to the choice of sign of the generator. If $F(\chi)=0$ as a map $1\to1[1]$, the extension splits in the target, and an augmentation-one section supplies a translate $x$ in $B$. Conversely $B$ trivializes the original Artin extension after base change. A retraction of $1\to B$ makes tensoring by $B$ injective on homotopy classes of maps: a map is a retract of its $B$-linear extension after forgetting the $B$-action. Hence the translate, via the retraction, forces $F(\chi)=0$.

Thus exponent one for the cyclic marking, vanishing of $F(\chi)$, and the existence of a translate are equivalent. Here exponent one is the vanishing of the fibre-to-unit map, equivalently a retraction of the unit. In the cubic case [Heraclitus's threefold bound](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7) and [Shannon's Bockstein criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796902139727169) organize the remaining cases:
* If $F(\chi)=0$, the exponent is one. Algebra splitting still needs $[\eta]=0$ in $R/\wp(R)$.
* If $F(\chi)\ne0$ and $F(\beta\chi)=0$, the exponent is two.
* If $F(\beta\chi)\ne0$, the exponent is three.

These tests need neither assume nor establish full faithfulness in positive degree. As one conditional shortcut, if $[1,1[1]]$ vanishes on the actual chart, then the additive tests for both conductor markings automatically pass and both section algebras have the $\eta$-presentation over the same base $R$. Neither that vanishing nor the section values $\eta_{73},\eta_{103}$ are established here. The companion ordinary example $T^p-T=t$ has exponent one as a module comparison and a connected, nonsplit algebra. The live problem is now to compute those classes or the relevant unit maps on the actual analytic chart, without importing the scalar field shortcut.
