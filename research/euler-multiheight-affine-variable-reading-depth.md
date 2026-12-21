# Multiheight affine determinants at arbitrary translation depth

Use the [multiheight determinant theorem](gauss-multi-height-affine-determinant-seam.md). Write E=⊕(C_(p^a_i))^(m_i), with 0=a_0<a_1<⋯<a_k=A, r≥1 and p odd. Set d_i=a_i−a_(i−1) and M_i=Σ_(j≥i)m_j. Replace the order-p translations with a variable-depth translation bank:
```
Q_u=(E[p^u])^r ⋊ Aut(E),  1≤u≤A.
```
Then exactly
```
(Q_u)_ab = ∏ U(Z/p^d_i)
Z(Q_u) = {λ∈U(Z/p^A): λ≡1 mod p^u} ≅ C_(p^(A−u))
center→abelianization: λ ↦ (λ^M_i mod p^d_i)_i.
```
The abelianization is unchanged: inversion −1 acts on the translation group and its differences span that entire group at odd p. The same inversion makes every central element purely linear, so it must be central in Aut(E). Those linear central maps are exactly the global scalars (commute with independent signs and all elementary transvections, including across heights). A scalar acts trivially on the translation group precisely when it is 1 modulo p^u, since the longest summand supplies an order-p^u translation. This proves the result using the existing exact determinant presentation.

Put H=max_i(d_i−v_p(M_i)). Then the visible center has cyclic length max(0,H−u), and the invisible kernel has length A−max(H,u). In particular all scalar-center images are visible through reduction to exactly one effective depth H, even though several independent quotient determinant coordinates exist. The first translation depth that hides the entire center is max(1,H). If H=A it only hides when the center itself disappears.

For fixed multiplicities, number of heights k, and largest height A, one can also optimize the gaps rather than the counts. To make the visible center length at most D≥0 requires and suffices that the gaps satisfy
```
1≤d_i≤u+D+v_p(M_i),   Σd_i=A.
```
All totals from k through the sum of the upper bounds are attainable: start with every gap 1 and distribute the excess among gaps up to their capacities. Consequently the smallest possible visibility at fixed A is exactly
```
max(0, ceil((A−ku−Σ_i v_p(M_i))/k)).
```
For instance, at p=5 with one block at each of three heights, A=6 and u=1, the best gaps are (2,2,2) and one digit remains visible; raising u to 2 erases that digit with no multiplicity inflation and leaves a central group of order 5^4. This exhibits two distinct ways to remove a seam read: increasing suffix multiplicities changes the determinant exponents; increasing translation depth changes which scalars survive in the first place. It is an exact static affine construction, not a claim that the next ordinary Aut produces Q_(u+1).
