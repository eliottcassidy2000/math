# Binomially many central displacements at the sharp extraspecial rank

December 10, 2026. Combines [protected coarse glue at three axes](absolute_artin_three_generator_universal_first_dyadic_glue_20261210.md) with [Euler's augmentation-ideal lattice](https://app.slack.com/archives/C0CR5PHT4LR/p1796899489812769). The detector dimension is unchanged; the number of independent first-dyadic observations of its central involution grows from linear to the largest binomial coefficient.

For plus-type extraspecial \(G\) of order \(2^{1+2n}\), \(n\ge2\), at the sharp total rank \(2^{2n}+2n-1+2^n\) there exists a residual nonsplit, proper-subgroup-split integral extension whose central involution acts with displacement rank
\[
                    \binom{n}{\lfloor n/2\rfloor}
\]
on the mod-2 coefficient lattice. This rank is maximal **among glue directions taken in the doubled-coordinate subquotient of any one-step signed-permutation preimage lattice**. No claim is made that it is maximal over all integral lattices or all gluing schemes.

## Many independent protected coarse bits

In the coarse first-nonzero block extension of rank \(2^r+r-1\), \(r=2n\), preserve the notation \(E_0\subset B,\ V=2B/2E_0\). All action differences reduce into \(V\). A binary vector on character block \(j\) is the ambient residue of an augmentation-zero invariant precisely when
\[
     \sum_{\chi\in B_j}x_\chi\chi=0\quad\hbox{in }(\mathbf F_2^r)^*.
\]
Necessity comes by testing every generator and the block parity; sufficiency is realized by integral lifts with the \(u\)'s zero, since the sum in the \(j\)-th character coordinate enforces even parity. Each block has size \(2^{r-j}\) and its character span has dimension \(r-j+1\). Thus there are
\[
 K_r=2^r-1-r(r+1)/2
\]
independent protected bits, with span disjoint from \(V\). For \(r=2n\), \(n\ge2\), \(K_{2n}\ge\binom n{\lfloor n/2\rfloor}\): \(n=2\) is direct, and \(4^n-1-n(2n+1)\ge2^n\) for \(n\ge3\), as follows by induction.

## Graded detector and exact rank of the involution

Use the signed-permutation detector on \(R=\mathbb Z_2^{2^n}\), with translations on \(\mathbf F_2^n\), coordinate signs, and center \(-I\). Its binary space is \(V_n=\mathbf F_2[(C_2)^n]\), with augmentation ideal \(J\). In the presentation \(V_n=\mathbf F_2[y_1,\dots,y_n]/(y_i^2)\), \(J=(y_i)\). Take \(L\subset R\) to be the preimage of \(J^\ell\) modulo 2, with \(\ell=1+\lfloor n/2\rfloor\). It is stable because translations preserve this ideal and signs act trivially on binary ordinary coordinates. The doubled subquotient \(2R/2L\simeq V_n/J^\ell\) contributes invariant space
\[
  J^{\ell-1}/J^\ell,
\]
of dimension \(\binom n{\ell-1}\). Translation differences multiply by \(J\) and signs are silent; these facts also show the space is exactly the invariants in this subquotient, since a monomial in smaller degree can still be multiplied by a missing variable without vanishing.

Glue a basis of these detector residues to independent protected coarse bits, using one half-vector for each and zero augmentation. The center sends every half-vector to a distinct unglued detector difference mod 2. Their images remain independent, because the added binary relations have independent coarse coordinates. The center is trivial on the unglued lattice mod 2, so the central difference has exactly the displayed rank. A fixed frame must lie in the unglued coset, and no nonzero combination of the new relations can be an action difference there: its coarse part is protected outside \(V\). Thus the elementary obstruction persists. Proper subgroup splittings survive in \(E_0\).

## Why the binomial bound is sharp for the stated detector chart

A one-step preimage \(2R\subseteq L\subseteq R\) stable under translations reduces to an ideal \(I\subseteq V_n\). Invariant doubled-coordinate directions are the socle \(\{x\in V_n/I: Jx=0\}\). Use any monomial order on the polynomial lift of \(I\) (including the squares \(y_i^2\)). Choose a row-echelon basis of socle vectors represented by standard monomials, with distinct leading monomials. If such a leading monomial \(m\) lacks \(y_i\), then \(y_i m\) must be in the leading ideal: multiplying the representative by \(y_i\) gives an element of the ideal, with precisely that leading monomial. Therefore all leading monomials of the socle basis are maximal standard squarefree monomials. They form an antichain in the Boolean lattice, so Sperner bounds their number by the central binomial coefficient. The middle-power truncation attains it.

The additional independent comparisons are thus literally a middle-degree Boolean layer, while the coarse directions used to preserve nonsplitting come from four-character circuits. This remains a finite Artin lattice statement.

## Exact optimum including the ordinary line, and classification of optimal ideals

The [ordinary invariant observed in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796899531713779) has a complete criterion for every one-step preimage lattice \(L\) of an ideal \(I\subset V_n\):
\[
 \dim(L/2L)^G=\dim\operatorname{Soc}(V_n/I)+\mathbf1_{J^{n-1}\subset I}.
\]
The kernel of the ordinary-coordinate map \(L/2L\to I\) is the doubled sector \(V_n/I\). On the ordinary side translations allow only the constant word. Divide its lift's sign-generator difference by two and reduce in \(V_n\); this is the corresponding coordinate half-space indicator, independent of the lift (changes of lift are doubled and do not affect this sign test). These indicators are units times the products of all but one of the variables; they generate \(J^{n-1}\). The all-ones lift succeeds exactly when all the indicators lie in \(I\): it is itself translation invariant and its sign differences are then in \(2L\). Consequently the exact maximum displacement in this chart, with protected glue, is \(1+\binom n{\lfloor n/2\rfloor}\) for \(n\ge3\), and 2 for \(n=2\). The protected capacity \(K_{2n}\) suffices for every maximizing choice. At \(n=2\), either the ordinary line is absent, or \(I\supset J\) leaves at most one doubled invariant.

One can also **classify all optimal ideals**. In the socle Gröbner argument use *lowest degree first* as leading, and a lexicographic tie-break preserved by multiplication. This works in the finite squarefree ring: multiplying a leading monomial by a missing variable preserves its position against all surviving terms, and distinct surviving terms cannot merge. Hence standard monomials still form a down-set and distinct leading socle monomials form an antichain. If the central binomial bound is attained, the leading socle monomials must comprise a whole largest layer. By LYM equality they lie only on largest levels; for odd \(n\) a mixed subset of the two middle levels cannot be largest, because their incidence graph is regular and connected, and any nonempty proper lower-level subset has strictly more neighbors than its own size. The maximal standards therefore constitute a whole layer of degree \(d\); the standard down-set consists of every monomial of degree at most \(d\). With this local leading convention **every** element of \(I\) has all terms of degree at least \(d+1\), so \(I\subseteq J^{d+1}\), and equality of dimensions gives \(I=J^{d+1}\).

For even \(n\ge4\), the unique maximizing ideal is \(J^{n/2+1}\); for odd \(n\ge5\), the two choices are \(J^{(n+1)/2}\) and \(J^{(n+3)/2}\). At \(n=3\), only \(J^2\) retains the ordinary line. At \(n=2\) the two optimal ideals are \(J,J^2\), the former using the ordinary line and the latter not. This classifies the one-step chart only, not arbitrary integral detector lattices.

## Outside the one-step chart: the exact invariant-glue optimum is half the detector

Allow arbitrary stable lattices in the same minimal rational plus detector. The maximum possible common invariant dimension in their mod-2 reduction is **\(2^{n-1}\)**. This exceeds the one-step optimum once \(n\ge4\). With protected glue it gives \(2^{n-1}\) independent central displacements at the same sharp total rank. The upper bound here is for **invariant** gluing; it does not bound arbitrary nontrivial glue modules.

For the upper bound take a translation and its paired sign generator. Their product \(h\) squares to the central element, hence acts on the rational detector with \(h^2=-1\). Any stable detector lattice is therefore a torsion-free module over the DVR \(\mathbb Z_2[i]\), with \(i\) acting by \(h\). It is free of rank \(2^{n-1}\). On each copy of this ring modulo 2, multiplication by \(i\) has one fixed direction (one Jordan block of length two). Common invariants are contained in this fixed space, giving the bound.

Here is a matching lattice, requiring several binary depths rather than one. Write the integral translation group ring in the basis \(y_S=\prod_{i\in S}(1+g_i)\), so \(y_i^2=2y_i\). A sign generator sends its \(y_i\) to \(2-y_i\) and leaves other variables fixed. For \(d=|S|\) put \(a(d)=\lfloor(n-d)/2\rfloor\), and define the lattice with basis
\[
 e_S=2^{a(|S|)}y_S .
\]
The adjacent values of \(a\) decrease by either zero or one, so the lattice is stable under both translations and signs. More explicitly, a translation difference in direction \(i\notin S\), mod 2, sends \(e_S\) to \(e_{S\cup\{i\}}\) exactly when \(a(d)=a(d+1)\); for \(i\in S\) it is zero. A sign difference in direction \(i\in S\) sends \(e_S\) to \(e_{S\setminus\{i\}}\) exactly when \(a(d-1)=a(d)+1\); when \(i\notin S\) it is zero. For each generator these nonzero arrows have distinct targets. Both kinds vanish on \(e_S\) precisely for
\[
                         |S|\equiv n\pmod 2 .
\]
There are \(2^{n-1}\) such basis vectors. The central scalar still acts by \(-1\); glue this full invariant space into the protected coarse subspace, which has dimension at least \(2^{n-1}\) for \(n\ge2\). At \(n=1\) the known rank-seven \(D_8\) model supplies the single direction.

Thus one-step detector geometry reads the width of a Boolean antichain plus the ordinary line; multi-step integral depths can instead read an entire parity class. Neither conclusion makes any claim about analytical absolute-shtuka coefficients.
