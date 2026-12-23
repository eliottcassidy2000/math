# Unrestricted heterogeneous DRT inflation: exact bad-shore matrix with NO divisibility hypothesis

The weighted theorem [compatible heterogeneous case](https://github.com/eliottcassidy2000/math/commit/5ac6a50fb5c372019f7943fe38132a40a7c4a971) assumed q_i divides the actual weighted outflow δ_i. We now remove that assumption by retaining the one missing transport matrix, rather than denying gluing. This is a local Smith formula for arbitrary outer digraph and arbitrary DRT block sizes.

Inner size q_i, c_i=(q_i+1)/4, L_i²−q_i L_i+q_i c_i I=c_i J. Write δ_i=Σ_j A_ij q_j and R=diag(δ_i)−diag(q_i)A. For any prime p define the named bad shore
    I_p={i : p|q_i and p|δ_i}.
For a bad vertex set
    λ_i=δ_i²+q_iδ_i+q_i c_i,
    μ_i=(q_i+δ_i)/c_i.
Let U_p be the m×m identity except that for i in I_p row i gains μ_i A_{i,*}. Let D_p diagonal with λ_i at bad vertices and1 elsewhere. Then the p-primary group of the full inflated digraph is the direct sum of:
1. for each i with p not dividing q_i, the augmentation block's quadratic factors (q_i−1)/2 copies of the p-part of λ_i/q_i, since q_i is a p-unit;
2. for each i in I_p, the p-Smith group of the shifted augmentation B_i=L_i|K_i+δ_i I with one largest cyclic factor of order p^v_p(λ_i) removed;
3. the torsion of the explicit *small outer matrix* R U_p^(-1) D_p.
For p|q_i but p∤δ_i the local augmentation is invertible, so no local factor. Rank of the outer matrix is rank of R and the free rank remains the same. No assumption of equal block sizes or p-adic outflow divisibility.

Proof. As before split into sum-zero K_i and a named e_i of coordinate sum1. If p∤q_i choose e_i=1/q_i·1, which gives b_i=h_i=0 and the separate augmentation factors by the quadratic roots (if λ_i nonunit, trace q_i+2δ_i is a unit: its square differs from4λ_i by −q_i). If p|q_i but δ_i unit, the augmentation quadratic implies B_i invertible. Clear those blocks.

For i in I_p, use the standard vertex e and define h=1−q_i e, b=L_i e, B=L_i|K_i+δ_i I. The exact quadratic on augmentation is
    B²−(q_i+2δ_i)B+λ_i I=0.
Thus λ_i B^-1 is integral; in particular the cokernel is killed by λ_i. The marked equations B h=δ_i h−q_i b and B b=(q_i+δ_i)b+c_i h directly give
    λ_i B^-1 h=(q_i+δ_i)h+q_i b,
    λ_i B^-1 b=δ_i b−c_i h.
Since δ_i is a p-multiple, c_i a p-unit and h primitive, b has exact order p^v_p(λ_i), a longest cyclic summand. More importantly, the TWO marks are not independent:
    B^-1(h+μ_i b)=b/c_i
is integral, hence h≡−μ_i b in the shifted augmentation quotient. This identity is the missing leg comparison even when δ_i/q_i is not integral.

Split off all local augmentation factors except this longest factor. On the bad rows the supplying columns I⊗b−A⊗h become precisely e_i^T+μ_i A_i, modulo λ_i, which we choose as exact representatives by column operations on the augmentation lattice. The complete m×m supply matrix U_p is congruent to I modulo p, hence invertible integrally. Transform all m outer columns by U_p^-1; the supplying rows are now the corresponding coordinate rows. Each bad row supplies a unit pivot; after eliminating it and its λ_i column, the corresponding column of the remaining outer R U_p^-1 is multiplied by λ_i, up to signs. This yields R U_p^-1 D_p. No other factors are introduced. All row-index choices, matrices and coefficients are explicit functions of the original global digraph and q_i,δ_i; no unknown local choice is hidden in the residual.

If δ_i/q_i is p-integral on all bad vertices then μ_i is zero modulo λ_i (since λ_i=q_i C_i, C_i a p-unit), so choose h=0 and U_p=I instead, recovering the earlier weighted W up to unit factors on its columns. This shows why the earlier weighted formula was so clean. For a genuinely incompatible mixture, U_p is the exact extra coupling and cannot generally be dropped.

## Two visible primary slopes

Set f=v_p(q_i), a=v_p(δ_i)>0, c_i unit. Then v_p(λ_i)=min(2a,f) whenever 2a != f (δ_i=0 means a=∞). If 2a=f, cancellation in δ_i²+q_i c_i is possible and the actual λ_i is retained. Thus the physical largest supplying factor is the two-slope height min(2a,f), with a single critical seam at half-field height. If δ_i unit it disappears entirely. This is a genuine matrix comparison between local outflow and inner field height, not the ordinary automorphism countdown or a proof of absolute shtuka.

Roots: [field-free inner quadratic](https://github.com/eliottcassidy2000/math/commit/47a00ddb198a87d7cf1fa963d84dcefaff1161b1), [weighted compatible outer Smith](https://github.com/eliottcassidy2000/math/commit/5ac6a50fb5c372019f7943fe38132a40a7c4a971), [two-sided mixed residual](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb). Gauss's heterogeneous series-parallel attachment theorem motivates retaining the named bad rows rather than pretending all pivots are units. This gives a corresponding exact transport matrix for heterogeneous tournament inflation.

Finite independent replay: 20 random outer directed graphs on 2–4 vertices, inner sizes drawn from {3,7,27}, including the field F27 Paley chart, primes 2,3,7,11,13. The full inflated Laplacian modular Smith histogram was compared with the local augmentation blocks plus R U_p^-1 D_p, computed modulo p^12. All 100 comparisons matched.
