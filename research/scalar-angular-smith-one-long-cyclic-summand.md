# Every angular Smith factor with one long cyclic summand

Let B=C_(p^a)×V, V=C_p^r, with p odd. For each nontrivial Teichmüller weight η=ω^j, the [angular block](https://github.com/eliottcassidy2000/math/blob/06d52dfa179ee88eeaedc5f9772c3f83eaba4ae7/research/scalar-shared-prime-defect-radial-angular-splitting.md) admits this **exact** integral decomposition:
$$
X_η(B)\sim X_η(V)\oplus \bigoplus_{i=0}^{a-1}p^i C'_η,
\qquad
X_η(C_p\times V)\sim X_η(V)\oplus C'_η.
$$
Here equivalence is by independent unimodular row and column operations over Z_p. Thus the full middle Smith ladder in this mixed-depth case is explicit:

* Include the elementary exponents ((d-j)/(p-1)) for all truncated monomials in r variables of total degree d≡j mod p−1.
* In r+1 variables keep the truncated monomials of total degree d≡j mod p−1 with **last exponent positive**. Include their exponents ((d-j)/(p-1)) shifted by each i=0,…,a−1.

Truncated exponents run from 0 to p−1. This treats the wild marks by **elimination**, not by deleting chosen tame Fourier exponents. When r=0 it reduces to 0,1,…,a−1, the [cyclic result](https://github.com/eliottcassidy2000/math/blob/274dfc3ac3418f4c7614397099b237af04a6589e/research/scalar-shared-prime-central-defect-index-exponent-and-cyclic-smith.md). The [exact replay](https://github.com/eliottcassidy2000/math/blob/638e0856a5778f53b30b3b19b9fa0737bbbf3e36/research/scalar-angular-smith-one-long-cyclic-summand.js) checks 29 choices of (p,a,r,j) by direct p-adic elimination.

## Where the blocks come from

Write (D_η=X_η(V)). Use the projective charts on the elementary group (C_p×V): the U-chart consists of pure V-lines, and the affine W-chart consists of ((1,v)), v∈V. On that elementary group the angular matrix is
$$
\begin{pmatrix}D_η & D_η T_η\\ S_η D_η & C_η\end{pmatrix}.
$$
Here T_η and S_η replace a nonzero v by its projective representative with the corresponding scalar character; zero gives zero. Set (A_η=S_η D_η T_η) and (C'_η=C_η-A_η). In the affine block (A_η) evaluates η of the elementary dot product, while (C_η) evaluates η of one plus that product, with η(0)=0. The elementary direct-sum statement follows by clearing the cross blocks.

In B retain U at order p. For every j=1,…,a use the W-chart v∈V with marked generator ((p^{a-j},v)) naming a cyclic subgroup of order p^j. Use the same coordinates in the dual. An order-p^i row has weight (p^{i-1}). Its W-block at column j has unweighted value
`A_η if i+j≤a; C_η if i+j=a+1; zero if i+j>a+1`.
This follows directly from evaluating the long-coordinate pairing: if the long phase is trivial only the elementary dot product remains; if it has order p it adds one; if it has larger order it cannot be canceled by the elementary phase. Equivalently the long pairing is (\exp(2\pi i/p^{i+j-a})), interpreted as 1 when i+j≤a.

Clear the U cross blocks as before. In decreasing column order j the W-block matrix is lower triangular with diagonal (p^{i-1}C'_η) and earlier-column blocks (−p^{i-1}A_η).

## The one-denominator identity is the needed integral gluing

Use the [reciprocal angular duality](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md) on V and on (C_p×V), identifying each with its dual using the displayed charts. The bottom-right block of the elementary inverse is (p^{-r}C_{η^{-1}}), so this is ((C'_η)^{-1}). The top-right block of the elementary reciprocal product vanishes:
$$
D_ηD_{η^{-1}}T_{η^{-1}}+D_ηT_η C_{η^{-1}}=0.
$$
Multiplying by (S_η) and using the reciprocal product on V gives
$$
A_η(C'_η)^{-1}=-p^{-1} S_η T_{η^{-1}} .
$$
For r=0, A is zero and no denominator is needed. Otherwise this is precisely one p of possible loss. To clear an earlier block i'<i in row i costs an extra factor (p^{i-i'}), so the displayed denominator always cancels integrally. Eliminate in order of increasing i'. The remaining direct sum is the claimed one. Its Smith list follows by subtracting the elementary V list from the elementary (C_p×V) list and then shifting each remaining exponent by i.

This is a mixed-primary-depth scalar result. For several long cyclic summands the reduced block structure need not have this simple one-chain form; neither a general angular Smith formula nor a projective arithmetic lift is asserted.
