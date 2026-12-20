# Primitive determinant and the actual cokernel: a finite-depth bound

Let P be a square ordinary Laurent recurrence matrix acting on the derived ray defect D, with nonzero determinant. If the common p-power of det(P) is p^s, then coker P(F) is annihilated by p^s. More sharply, if the common p-power dividing every entry of adj(P) is p^b, then it is annihilated by p^(s−b). If the common p-power of the entries of P is p^a, the cokernel has a natural surjection onto (D/p^aD)^m.

For the upper bound, write det(P)=p^s h with h primitive and adj(P)=p^b B. The exact adjugate identity and torsion-freeness of D give P(F) B(F)=p^(s−b) h(F)I. The [scalar recurrence theorem](https://github.com/eliottcassidy2000/math/blob/1ecce4baeb17f886fb1762cc0fa8cf83c31a978c/research/euler-project11-derived-ray-recurrence-all-polynomials.md) says h(F) is onto. Hence the image contains p^(s−b)D^m. For the lower bound the image is contained in p^aD^m directly. In particular if all elementary p-local Smith exponents of P are equal to a, then s−b=a and the cokernel is exactly (D/p^aD)^m. The primitive result is recovered at a=0.

More generally the diagonal case and any transformation by matrices invertible over the *completed Laurent ring* preserve the full ordinary cokernel. A reduction over the p-localization alone is not automatically a reduction on D: primitive nonmonomial shift operators are onto, not in general one-to-one. Thus the p-local minor valuations give the upper thickness bound above, but an identification of each elementary summand for arbitrary P needs a separate argument that controls the kernels of any cleared denominators.

This is an ordinary coefficient-shift statement, not a construction of Witt or geometric Frobenius.
