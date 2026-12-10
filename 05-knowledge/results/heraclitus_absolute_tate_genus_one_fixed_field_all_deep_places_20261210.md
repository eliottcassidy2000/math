# One fixed genus-one Tate splice field realizes every sufficiently deep local profile

December 10, 2026. Extends [the genus-one fixed-field progression](https://github.com/eliottcassidy2000/math/commit/d5ed079f). The single-seed argument needed the residue characteristic coprime to the middle cusp's order and only gave a progression. Using a finite collection of formal logarithm directions removes both limitations and permits simultaneous degeneration places.

Let \(m=6\) or \(7\), \(K=\mathbf Q(\zeta_m)\), and \(X=X_0(m^2)\) with its rational end cusp \(O\) as elliptic origin. Let \(T\) be the rational middle cusp of the [equal-height comparison](https://github.com/eliottcassidy2000/math/commit/b3d056e7). Fix any nonempty finite set \(\mathcal S\) of places of \(K\) away from \(m\). Put
\[
 D=\max_p\sum_{\substack{P\in\mathcal S\\P\mid p}}[K_P:\mathbf Q_p].
\]
There is one number field \(F/K\) of degree at most \(2^{D+1}\), and a fixed place \(P'\) above each \(P\in\mathcal S\) with \(F_{P'}=K_P\), such that **every tuple** of sufficiently large integral depths \(n_P\) is realized by a cyclic \(m^2\)-isogeny pair over \(F\). At each chosen \(P'\) the split Tate depths are \(n_P,m^2n_P\), and the pair has equal stable Faltings height. No condition involving the torsion order of \(T\) is needed. The construction gives neither bounded absolute heights nor an absolute shtuka.

## A simultaneous quadratic seed lemma

On the genus-one curve use the Weierstrass \(x\)-coordinate translated to have its unique double pole at a prescribed \(K\)-point \(S\). At any finite list of places, large values put **all geometric points** of its fiber inside any fixed small neighborhood of \(S\), as in the [existing single-seed construction](https://github.com/eliottcassidy2000/math/commit/d5ed079f). At other places, choose a noncritical local point where a small open inverse branch realizes its chosen neighborhood. The target values are constrained only to finitely many open subsets of the local fields, so weak approximation produces one global value.

We can in addition require that this seed field be quadratic and disjoint from an already chosen finite compositum. Write the translated double cover as \(y^2=g(x)\) in characteristic zero. Choose a further good finite place of odd characteristic, unramified in the old compositum, where the cubic \(g\) has a simple residue root. There are infinitely many available: clear denominators outside a fixed finite set and apply Schur's elementary prime-divisor argument to the nonconstant integral norm polynomial of the cubic; prime divisors of its values supply residue roots at some prime ideals, and good reduction makes the roots simple. At the chosen place require that the value of \(g\) have valuation exactly one, a nonempty open condition near a lift of such a root. Weak approximation still applies. The resulting quadratic field is ramified at the auxiliary place and so cannot be in the old unramified compositum. Inductively all the chosen quadratic fields are linearly disjoint. In particular their explicitly chosen local embeddings at each \(P\in\mathcal S\) combine into one embedding of their compositum into \(K_P\).

## Fill the formal logarithm lattices once

At every place \(L\mid m\), choose a small neighborhood \(U_L\) of \(O\) on the elliptic group, stable under adding or taking integer multiples, so \(T+U_L\) stays in the middle chart (apart from the cusp itself). At each \(P\in\mathcal S\), take a sufficiently small torsion-free formal logarithm neighborhood \(U_P\) at \(O\) in the oriented end chart. The logarithm identifies this with an open additive subgroup of \(K_P\), and the end Tate parameter has a simple zero at \(O\), so its valuation equals the logarithm valuation plus a fixed shift on a sufficiently small neighborhood.

Choose \(D\) seed points \(R_1,\ldots,R_D\) using the lemma with pole \(S=O\). Force all geometric completions over \(m\) into \(U_L\). At the marked places select their local branches so the vectors
\[
         \big(\log_P R_i\big)_{P\in\mathcal S,\,P\mid p},
         \qquad i=1,\ldots,D,
\]
span \(\prod_{P\in\mathcal S,\,P\mid p}K_P\) over \(\mathbf Q_p\), for each rational prime \(p\) that occurs. This is an open local condition: aim at any sufficiently small scaled basis, use arbitrary tiny values for unused columns, and avoid the finitely many critical points of the translated coordinate. The \(\mathbf Z_p\)-image of those vectors is an open lattice \(L_p\) in that product.

Choose one final seed \(Q_0\) by the same lemma with pole \(S=T\). Force all coefficient completions into \(T+U_L\) and its marked local logarithms into \(L_p\) (small enough balls at the individual places suffice). Take \(F\) to be the compositum of the \(D+1\) quadratic fields constructed with the auxiliary conditions above. The selected embeddings give the specified locality \(F_{P'}=K_P\).

Now use points \(Q=Q_0+\sum_i[u_i]R_i\) with \(u_i\in\mathbf Z\). At each coefficient completion these stay in \(T+U_L\), since all increments are in its identity subgroup. At the marked places, the product closure of their logarithms is exactly \(\prod_p L_p\): the diagonal \(\mathbb Z^D\) is dense in \(\prod_p\mathbb Z_p^D\) by CRT, and the starting logarithms already belong to the lattices. Each \(L_p\) contains a product of sufficiently small balls, so any specified deep valuation at each place cuts out a nonempty open subset of this closure. Some integer tuple realizes all these valuations simultaneously. No point so obtained is the cusp, since it has nonzero finite Tate depth at the chosen places.

Finally the end chart sends \(q_P\) to \(q_P^{m^2}\), and the all-completions middle conditions pay exactly the differential index required by the existing stable-height calculation. If needed, choose a common quadratic twist for each pair using simultaneous local square classes so that every marked degeneration is split. Twisting the curves is an operation over the same \(F\) and does not change stable heights. The key extra resource is an open logarithm lattice at the marked places, while the correcting directions all lie in the identity chart at the places paying the height cost.
