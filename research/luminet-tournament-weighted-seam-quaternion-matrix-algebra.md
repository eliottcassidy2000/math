# The weighted dodecahedral tournament contains the quaternion algebra

Combine the [projective switching model](https://github.com/eliottcassidy2000/math/blob/a0409bea4ae3f17c4a0f2394e4e14f61c0008e24/research/luminet-dodecahedral-tournament-holonomy-arrangements.md) with the [marked triangle trace](https://github.com/eliottcassidy2000/math/blob/f3ad67424455d57ed6ad3547a36230ef536072ac/research/dodecahedral-space-marked-tournament-quaternion-triple.md). The unthresholded comparisons on the 60 antipodal pairs are the imaginary part of an exact quaternionic matrix representation of rank four. The ordinary tournament records the sign of this matrix in a chosen direction. Here we retain the signed magnitudes.

Choose one unit quaternion g_i from each antipodal pair in the binary icosahedral group, and let X have those quaternions as its 60 rows in real coordinates. Then XᵀX=15I. To see this without selecting a special section, double the sum of outer products to recover the sum over the entire group. That sum commutes with every left multiplication, in particular the quaternionic units i,j; each eigenspace is invariant under left multiplication by all quaternions. Any nonzero such subspace is all of H, since v nonzero implies H v=H. The trace then determines the scalar.

For any quaternion z, let R_z(x)=xz (right multiplication as a real linear operator on columns). Define A_z=X R_z Xᵀ/15 and P=A_1. For imaginary z these are the normalized tournament weights: 15(A_z)_{ij}=⟨g_i,g_j z⟩=⟨Im(g_j⁻¹g_i),Im(z)⟩ with the *positive* sign, equivalently −⟨Im(g_i⁻¹g_j),Im(z)⟩. Thus the chamber convention in the linked switching model uses −A_z. The sign convention is held fixed in all products below.

The full algebra satisfies
```
P²=P, rank P=4,
A_z A_w = A_(wz),
A_u A_v + A_v A_u = −2(u·v)P       for imaginary u,v,
A_u² = −|u|²P.
```
All follow directly from XᵀX=15I and R_z R_w=R_(wz). In particular any nonzero imaginary weight matrix has nonzero eigenvalues ±i|u|, each twice. Its square recovers P, so one weighted direction determines all pairwise real products of the lifts. The factorization is compatible with arbitrary changes of projective section: X becomes D X and all matrices become D A D for the same diagonal sign matrix D.

There is also a direct switching-invariant third-order readout:
```
tr(A_u A_v A_w)=4 det(u,v,w).
```
Indeed tr(A_z)=tr(R_z)=4 Re z, and Re(w v u)=det(u,v,w) for imaginary u,v,w. Expanding the matrix trace sums products around ordered triangles using one channel from each direction. Every switch sign occurs exactly twice. Pairwise traces see only dot products, and one triangle trace (summed over the marked cells here) sees the handed frame. This is an exact counterpart to the ordered cubic in the phase-comparison work: symmetrizing traversal order erases the distinguishing read. The formulas are for signed comparison magnitudes, not for their sign-only threshold and not an astronomical identification.
