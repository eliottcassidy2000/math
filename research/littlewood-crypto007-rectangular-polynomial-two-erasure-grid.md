# 007: Sharp finite-field two-erasure verification bank on a rectangular polynomial grid

Scope: [000007-verified-ml-dsa](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000007-verified-ml-dsa) is a verification/engineering directory, manifest only. We consider a generic finite polynomial identity test-bank problem, not that code or signature verification.

Let P be the space of polynomials with individual degrees <a_i on k coordinates, all a_i>=2 and k>=2. Put D=prod_i a_i. Choose an a_1 by ... by a_k rectangular grid, giving D independent evaluation functionals (tensor Lagrange interpolation). Want to add two further points so ANY D retained evaluations determine the polynomial, meaning two announced erasures of point values are tolerable.

**Exact field-size threshold:** there exists such a designed grid and two extra affine points over F_q iff q>=D+1.

Proof. In Lagrange basis, the D grid reads form the identity matrix. Let b,c be the two extra points, and write u_v=L_v(b), w_v=L_v(c) for each original grid node v. This is a D+2 point bank with two-erasure property iff all u_v,w_v are nonzero, and all ratios u_v/w_v are pairwise distinct. Indeed the only nontrivial erasure cases are one grid read plus one extra (a coefficient must be nonzero), and two grid reads (the 2-by-2 minor must be nonzero). Since every ratio lies in F_q*, D<=q-1 is necessary.

For sufficiency choose b=(0,...,0), c=(1,...,1). Let gamma generate F_q*. Set radix weights s_i=prod_{j<i} a_j. In each coordinate i choose a distinct set of a_i powers
r_{i,j}=gamma^(h_i+s_i j), j=0,...,a_i-1,
with h_i chosen so no exponent is zero mod(q-1). Such h_i exists: each subset has size a_i<q-1 (since k>=2, a_i<=D/2<= (q-1)/2). The distinctness within each set follows from mixed radix and D<=q-1. Define the coordinate nodes v_{i,j}=1/(1-r_{i,j}); these avoid 0 and1 and are distinct.

For a univariate Lagrange basis in coordinate i,
L_{i,j}(0)/L_{i,j}(1) = constant_i * (1-v_{i,j})/(0-v_{i,j}) = constant_i * r_{i,j},
since numerator and denominator evaluate the full root product with the node's own factor removed. Tensor the coordinates. The aggregate ratio for grid node j-vector is a nonzero common factor times gamma^(sum h_i + sum s_i j_i), and the mixed radix sums run exactly from 0 to D-1. They are distinct modulo q-1, so all ratios are nonzero and pairwise distinct. The criterion proves sufficiency. For one nontrivial coordinate only, the affine requirement would instead need q>=D+2 to place two additional distinct points.

Example: a 2-by-2 grid has D=4 and the exact field threshold q=5 for a six-point two-erasure bank; a 3-by-3 grid needs q>=10 (so the first finite field size available is prime power 11) and eleven points. These are nominal interpolation read counts, not claims about physical or adversarial queries.

Three archive roots: [exterior-page contact moments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exterior-page-contact-moments-and-matching.md), [affine all-prime-power erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-all-prime-power-directions-one-erasure-sharp-remainder-theorem.md), [common-frame interpolation](https://github.com/eliottcassidy2000/math/commit/b40da265b2e714c91daa8ae4565c5a17c48af30e). This extends the mathematical packet and folded-polynomial sessions by an exact multiplicative mixed-radix seam, not a cryptographic verification method.
