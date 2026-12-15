# Radial and angular Smith blocks for any shared p-center

Let p be odd, (P=C_p\times B) with finite abelian p-group B, and work over Z_p. Write (M_X,L_X,W_X) for the scalar maximal order, rational-valued character lattice, and full mark lattice of X, respectively. Dilation of the first factor by F_p^× acts on the scalar defect. This note gives its full trivial block and describes the nontrivial blocks by explicit projective incidence matrices. Restricting to invariants of −1 keeps the even angular blocks, not all of them.

For a subgroup U≤F_p^× acting on the first coordinate, the exact decomposition is
$$
(M_P/L_P)^U\cong (M_B/L_B)\oplus(W_B/L_B)\oplus
 \bigoplus_{\substack{\eta\ne1\\\eta|_U=1}}\operatorname{coker}(X_\eta).
$$
Index (X_\eta) by nontrivial cyclic subgroups D of the dual of B and C of B. Choose a generating character χ_D and a generator g_C. Write (|D|=p^i). Its entry is zero unless χ_D(g_C) has order exactly p; when χ_D(g_C)=ζ_p^b with b≠0, the entry is (p^{i-1}\eta(b)), up to multiplying rows and columns by units and choosing the inverse convention for η. Here η takes its Teichmüller values in Z_p. In particular at p=3 and U={±1} there are no angular blocks: **any** central B gives precisely the two displayed radial defects. This goes beyond the cyclic and elementary-abelian cases.

## Block elimination

Cyclic marks of P consist of the first axis, pure B marks, and for each nontrivial C a family of mixed marks (\langle(a^t,g_C)\rangle), t∈F_p^×. The first axis and mixed marks have no strict p-predecessors and weight p. Pure B has the old incoming depths. The same description parametrizes the dual character rows.

Remove the pure-row contributions to mixed columns by subtracting (p^{h_B(C)}) times the normalized pure C-edge from each normalized mixed C-edge. This is integral: a pure B row has the same value on C and its tilted copies; their parents also agree. The pure block is now (M_B/L_B). The first-axis character minus its degree fills the first-axis normalized edge by −1, and has value −p on each mixed mark.

For a mixed dual row with first-character parameter r≠0 subtract the pure B row of the same conductor D, then subtract (p^{i-1}) times the first-axis difference to kill its axis value. With t the column tilt, evaluate the resulting row and divide by the edge weight p. Its block over t,r is:
* zero when χ_D(g_C)=1;
* (p^{i-1}(J+P_b)) when χ_D(g_C)=ζ_p^b with b≠0, where (P_b) matches rt=−b;
* (p^{i-1}J) when χ_D(g_C) has order greater than p.

Here J is the all-ones matrix of size p−1. These are the three Ramanujan-sum cases: the p-th-root phase contributed by the tilted coordinate can cancel a character value of order p, and cannot cancel a value of higher order. Scalar dilation permutes tilt indices regularly; take the Z_p character basis of this group (its order is a unit). In the trivial sector the three entries become 0, (p^i), and (p^{i-1}(p-1)). These are exactly the identity value minus the mark value of the primitive B orbit row. Removing its constant row and root column shows this radial block is (W_B/L_B). Off the trivial sector J vanishes and the matching permutations give precisely the (X_\eta) blocks. In taking U-invariants the averaging projector is integral, so the decomposed cokernel is the claimed invariant quotient.

## Elementary centers: how this matches the even-monomial census

For (B=C_p^n), take η=ω^j, 1≤j≤p−2, with ω the Teichmüller character. Then (X_\eta) is a projective submatrix of the full Fourier transform, divided by the Gauss factor (G_j=\sum_{a\ne0}\omega(a)^{-j}\zeta_p^a). Indeed a column is the Fourier transform of the corresponding weighted scalar orbit; substitution a·⟨x,y⟩ proves the incidence entry and gives zero on orthogonality. The uniformizer valuation of G_j is j: in the expansion of ζ_p^a about 1 the terms of degree smaller than j vanish modulo p by summing powers, and the degree-j coefficient is (-1/j!\pmod p).

Over Z_p[ζ_p] the Fourier columns can be replaced unimodularly by products (prod_i(\zeta_p^{x_i}-1)^{a_i}), (0≤a_i≤p-1). Dividing each by its uniformizer power (|a|) yields a basis modulo the uniformizer because the reductions are the truncated ordinary monomials. Scalar dilation preserves the resulting degree filtration, and on the monomial acts by degree mod p−1. Its eigenspace projector preserves the filtration and reduction. Consequently (X_{\omega^j}) has one Smith exponent ((|a|-j)/(p-1)) for each such multi-index of degree j mod p−1. The radial full-coordinate lattice uses degrees divisible by p−1 and exponent (|a|/(p-1)); the pure maximal order removes the root and shifts the remaining exponents down by one.

For the inversion projector, take even j only. The independent [even-first-coordinate census](https://github.com/eliottcassidy2000/math/blob/30987e3687b6b1cabaf5e7e0ebd356f5ab01c9c9/research/scalar-shared-prime-elementary-center-full-smith.md) is recovered by identifying the first exponent 0 with the pure block, exponent p−1 with the radial block, and intermediate even exponent e with angular weight j=p−1−e. The [direct matrix replay](https://github.com/eliottcassidy2000/math/blob/6cd5d23b4ad7a703c56d4700680d826e8dc5c39a/research/scalar-shared-prime-defect-radial-angular-splitting.js) checks ten elementary cases through mark size 95. The new reduction also applies when B has higher p-power depths and is not elementary, where the angular incidence entries retain their conductor weights.
