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
