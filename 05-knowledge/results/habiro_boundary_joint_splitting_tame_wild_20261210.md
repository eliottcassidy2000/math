# Three different joint splitting laws on one curved-model Kummer boundary

December 10, 2026. For the curved algebra \(R\) of characteristic \(p\), use the [formal-disk boundary](fermat_habiro_formal_disks_kummer_boundary_20261210.md) on \(U=\operatorname{Spec}R[1/P]\) and the [tame Brauer block](fermat_habiro_higher_tame_boundary_brauer_20261210.md). Write \(J_n=(\mathbb Z/n)^{\mathbb N}/(\text{finite support})\). A splitting degree **of a boundary subgroup** means that we may choose representatives modulo classes extending to \(R\), and ask for a single cover of \(U\) on which all chosen representatives are trivial. The statements are about \(U\), not about extending an arbitrary tame generic class or about the actual shtuka chart.

For a finite subgroup \(H\le J_n\) with \(p\nmid n\):
- The least finite étale splitting degree of the **Kummer** boundary subgroup is \(|H|\), and all such degrees are divisible by \(|H|\).
- For the **cyclic Azumaya Brauer** boundary subgroup it is \(\exp H\), and all such degrees are divisible by \(\exp H\).

One may additionally choose the lacunary factors so that for **every** \(r\ge1\) and every subgroup \(H\le J_{p^r}\) (even an infinite one), the least finite locally free splitting degree of its **flat Kummer** boundary subgroup is \(\exp H\). Here the upper cover is purely inseparable, and the lower bound holds even for representatives prescribed only up to generic boundary equivalence.

## Tame Kummer: order of the subgroup, not exponent

Any finite constant extension \(k'/\mathbb F_p\) preserves the disk readout \(d(U_0)\bmod n\) for every free ultrafilter \(U_0\). Indeed replace the coefficient fields in each moving disk by \(k'((\pi_i))\); a fixed finite basis of \(k'\) commutes with the macro-scale quotient, and the order of \(z\) remains 1. A class extending across \(R\otimes k'\) has zero disk order modulo \(n\), by the usual unit test on the formal disk. Thus the boundary subgroup survives injectively after adjoining \(\mu_n\). The base after this extension is connected, since the domain proof by moving Gauss windows applies with \(k'\) in place of \(\mathbb F_p\).

Take any representatives of generators. After making \(\mu_n\) constant, the subgroup they generate in \(H^1(U_{k'},\mu_n)=\operatorname{Hom}_{\mathrm{cont}}(\pi_1(U_{k'}),\mathbb Z/n)\) has at least \(|H|\) elements, since it surjects onto the surviving boundary subgroup. The quotient of the fundamental group that kills all these characters has size equal to the size of that character subgroup (finite abelian duality). Every connected component of a finite étale cover splitting the characters has degree divisible by that quotient size. Summing components, and using that the total degree does not change after constant base extension, proves the lower bound.

For the upper bound, take invariant factor generators of \(H\) of orders \(d_1,\ldots,d_b\). Discarding finitely many entries, each generator's sequence can be written \((n/d_j)\mathbf a_j\) modulo \(n\). It has a representative \(P_{\mathbf a_j}^{n/d_j}\) in the [Kummer sequence](https://stacks.math.columbia.edu/tag/03PK). Adjoin an actual \(d_j\)-th root of each unit \(P_{\mathbf a_j}\) on \(U\). The product cover is finite étale of degree \(\prod_jd_j=|H|\), and splits the chosen representatives. In fact it is connected after the finite constant extension above, since every nonempty component must already have at least the total degree.

## Tame Brauer: one common constant tower

The same normalized generator has cyclic-algebra representative \((\chi_{d_j},P_{\mathbf a_j})\): in the cyclic-algebra symbol the factor \(n/d_j\) can be moved from the unit to the constant character, of order now \(d_j\). The constant extension of degree \(\operatorname{lcm}_jd_j\) kills all these characters simultaneously, so splits all the chosen Brauer classes. Conversely, for any chosen representatives whose pullbacks to a finite étale cover vanish, restriction followed by corestriction multiplies their Brauer classes by the degree. It therefore multiplies their boundary classes by the degree as well. Since the disk residue injection preserves the order of every element of \(H\), the degree is a multiple of \(\exp H\).

For instance two independent order-\(n\) elements supported on different infinite residue classes of indices need degree \(n^2\) as Kummer classes but only degree \(n\) after cupping with the same constant Frobenius character. No one disk needs to see both independent reads.

## Flat Kummer: pack all sequences into one inseparable direction

In the construction of the factors \(F_i=1-u^{-\nu_i}t^{M_i}\), let \(\nu_i=i!+1\) as before and choose the primes \(M_i\) to satisfy the additional congruence
\[
 M_i\equiv 1\pmod{p^{v_p(i!)}}.
\]
Dirichlet's theorem supplies arbitrarily large primes in the required progression, so all the lacunarity and disk-window conditions remain available. For a fixed \(q=p^r\), the tail then has \(M_i\equiv\nu_i\equiv1\bmod q\). Discard its finitely many early factors, which are units on \(R\). In every \(u^a t^b\) monomial of any tail product we have \(a+b\equiv0\bmod q\), because it holds in each factor. Multiplying by a bounded signed exponent or taking the ratio of two tail products preserves the resulting subfield condition.

Set \(w=t/u\). The [finite free Frobenius basis](fermat_habiro_generic_flat_kummer_hasse_poles_20261210.md#3-no-generically-trivial-flat-p-power-torsor-is-lost) writes any such positive-exponent tail product as \(\sum_{j=0}^{q-1}w^j b_j^q\) with \(b_j\in R\): only residue pairs \((-j,j)\) occur, and changing to \(w^j\) adjusts the old basis vector by a \(q\)-th power of a unit. Over the single cover \(W^q=w\), this sum is the \(q\)-th power of \(\sum_jW^j b_j\). Its root is a unit after passing to \(U\), and ratios can be handled there too. For \(H\) of exponent \(d=p^a\le q\), each sequence is eventually divisible by \(q/d\); normalize individually as before, and use just \(W^d=w\). The cover is finite locally free of rank \(d\) and splits all the normalized classes at once, without choosing a finite basis for \(H\).

For the lower bound choose a class of boundary order \(d\) (it exists since the exponent is a bounded power of one prime). Its generic image modulo the extendable subgroup has order \(d\) by the [generic Hasse-pole obstruction](fermat_habiro_generic_flat_kummer_hasse_poles_20261210.md); hence every representative in \(F^\times/F^{\times q}\), \(F=\operatorname{Frac}R\), has order at least \(d\). In a field of characteristic \(p\), the order of a class in \(F^\times/F^{\times q}\) equals the degree of adjoining a \(q\)-th root: both are \(p^k\) exactly when \(k\) is the smallest index for which the element is a \(p^{r-k}\)-th power in \(F\), by injectivity of Frobenius. Each residue field of a splitting finite \(F\)-algebra must contain that root, so each such field degree and the total rank are divisible by \(d\). This also covers nonreduced finite flat splitting covers. Nothing in this argument promotes the purely inseparable extension to an étale one.

## A two-coordinate control with exact degree \(p^{2r}\)

The exponent-only law is a feature of the chosen line, not of wild Kummer theory in general. One can interleave two infinite banks on one fixed open: take \(\nu_i=i!+1\) in the first bank and \(\nu_i=i!\) in the second, retaining \(M_i\equiv1\bmod p^{v_p(i!)}\) throughout. The moving-window hypotheses only require positive \(\nu_i\), the stipulated relative choices of \(M_i,N_i\), and \(p\nmid M_i\); all can be imposed for this interleaving. The first bank reads \(w=t/u\) and the second reads \(t\). For \(q=p^r\), the all-ones tail products \(A,B\) on the two banks are in \(F^q(w)\) and \(F^q(t)\), respectively. Each has generic class of order \(q\) by the separate Hasse-pole test, so neither lies in \(F^p\). In particular \(A\) generates the degree-\(q\) simple purely inseparable extension \(F^q(w)/F^q\): all proper intermediate fields are in \(F^q(w^p)\subset F^p\). The same holds for \(B\) and \(t\). Consequently adjoining \(q\)-th roots of these **specified unit representatives** gives
\[
 F(A^{1/q},B^{1/q})=F(w^{1/q},t^{1/q})
                  =F(u^{1/q},t^{1/q}),\qquad [F^{1/q}:F]=q^2.
\]
Thus the two specified unit torsors have exact common finite flat splitting degree \(q^2\), attained by adjoining \(w^{1/q}\) and \(t^{1/q}\) on the fixed open. This last assertion fixes the representatives; it does not rule out changing both by classes extending to \(R\) to reduce their joint degree.

## Archive bridges

- [Two-root extension-degree antichains](https://github.com/eliottcassidy2000/math/commit/ba16b8ae9eb3d2b2ffe68f2ec82be35e2f4ec236) suggest stating a degree-divisibility condition rather than only constructing one witness.
- [Shared-seed Collatz certificates](https://github.com/eliottcassidy2000/math/commit/91d481eed8d68393e211a8bfd82591ea3fd025b1) distinguish separate choices from one shared seed. Here all tame cyclic algebras use one constant tower, and all selected flat classes use one inseparable coordinate, although the tame Kummer characters retain independent orders.
- [Compatible pairing and CRT rank](https://github.com/eliottcassidy2000/math/commit/453fa4c73c080e937fb104db99b68ec42464870f) suggests checking the rank after a change of coordinates or scalar field. Here the order-\(z\) tests guarantee that making the roots of unity constant cannot collapse the finite boundary subgroup.
