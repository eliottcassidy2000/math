# Different links in a triangular chain leave different exact-depth signatures

The [all-depth lift calculation](https://github.com/eliottcassidy2000/math/blob/0e2f27640433a2d79e6e1d8b6fd6920e3e340493/research/project11-all-depth-bockstein-exact-exponent-layer.md) treats A=pI+hN_m with the same primitive polynomial on every link. Let the individual superdiagonal entries instead be h_1,…,h_(m−1), each primitive (its residue is nonzero in R_1=F_p[T,T⁻¹]). For 1≤r≤m put H_(r−1)=h̄_1⋯h̄_(r−1), using H_0=1. Then the marked liftable submodules are exactly

    L_r = H_(r−1) R_1 e_1,     L_(m+1)=0.

Indeed the mod-p chain forces coordinates 2,…,m to vanish in every L_r. For a lift to precision r, the equations p x_i+h_i x_(i+1)=0 force x_i divisible by p^(i−1) for i≤r, by cancellation of each primitive link at finite precision. Dividing the first r−1 equations by p^i then gives x_1≡(−1)^(r−1)H_(r−1)y_r mod p. Conversely take x_i=p^(i−1)(−1)^(r−i)(h_i⋯h_(r−1))y_r for i≤r and zero afterwards. All equations vanish mod p^r. The last liftable submodule vanishes by the adjugate bound or the p-local Smith calculation.

Consequently, in the ordinary derived recurrence cokernel C, the exact-exponent layer U_r(C) for 1≤r<m is the dual of the *individual link* quotient R_1/(h̄_r); the top layer is E_1. Every such chain still has the same p-local exponents (0,…,0,m), since its upper-right minor is a product of primitive links and its determinant is p^m. Unit-residue monomials on some links make those specific lower layers disappear without affecting the other layers. Taking different prime-to-p polynomials on successive links prescribes different Laurent torsion at different exact exponents. The marked embedding of L_r remembers the whole prefix product, while the successive quotient remembers only the added link.

This is an ordinary polynomial recurrence statement, not higher Witt gluing.
