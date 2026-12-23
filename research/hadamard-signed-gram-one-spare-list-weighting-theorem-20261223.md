# Signed Gram weighting needs only one spare value per forbidden difference

Circular pass 52, directory 000214. Source intro proves the list 1-2-3 theorem for unsigned endpoint sums using a determinant/permanent principle. For signed net flows the Gram structure gives a sharper and more general exact list theorem.

Let a_1,...,a_m be nonzero real vectors in a common finite-dimensional Euclidean space. Let b_i be arbitrary real offsets. For each i let F_i be a list of r_i forbidden real values and L_i a set of r_i+1 distinct real choices. Then there exist x_i∈L_i such that simultaneously
```
b_i + <a_i, sum_j x_j a_j>  not in F_i   for all i.
```
The theorem needs no independence of the a_i, and no sign assumption on their inner products. It is sharp in the class already with one nonzero vector.

Proof: form the product polynomial
```
P(x)=prod_i prod_(c∈F_i) (b_i-c + sum_j <a_i,a_j>x_j).
```
Its total degree is at most R=sum r_i. The coefficient of ∏x_i^(r_i) equals the permanent of the R×R Gram matrix obtained by repeating a_i exactly r_i times, divided by ∏r_i!. To see it expand all linear factors (constant terms cannot give degree R), and label the r_i copies of each variable i; every assignment matching the desired exponents is counted ∏r_i! times in the permanent.

That permanent is strictly positive: if w_1,...,w_R are the repeated nonzero vectors, symmetrize w_1⊗...⊗w_R under all R! factor permutations, using the average symmetrizer. Its squared norm is per(Gram)/R!. The symmetric tensor is nonzero since under the identification with homogeneous polynomials it corresponds to the product of the nonzero linear forms w_i·z in a polynomial domain. Hence the indicated leading coefficient is positive.

For completeness, the finite-grid coefficient identity says that for any P of degree<=R,
```
[prod x_i^r_i]P = sum_(x∈product L_i) P(x) /
     prod_i prod_(y∈L_i,y!=x_i)(x_i-y).
```
Apply one-variable Lagrange interpolation to each monomial: the functional vanishes at exponent<r_i and equals one at exponent r_i; total degree R means only the target monomial can survive. Since the coefficient is nonzero some grid point has P(x)!=0. QED. For one vector and r forbidden values, a list of only r choices may all hit the forbidden affine values, proving sharpness.

**Tournament/graph dictionary.** Fix an orientation of each edge of a simple graph G and let a_e=e_u−e_v for uv oriented u→v. Then signed weighted score vector s=∑ x_e a_e is net outward minus inward weighted flow. Difference s_u−s_v equals <a_e,s>. With one arbitrary forbidden value per edge and arbitrary initial vertex scores, TWO distinct allowed weights per edge suffice to make every adjacent signed score different (or avoid any one requested difference). With r_e forbidden differences, r_e+1 choices suffice independently. In particular on a complete graph all weighted signed vertex scores can be made distinct from lists of two real choices; for prescribed positive magnitudes, taking each list {−w_e,+w_e} yields a genuinely oriented weighted tournament with distinct net scores. This is not the unsigned 1-2-3 problem: unsigned endpoint sums have a different, generally non-Gram coefficient matrix.

Additional edges not tested may be fixed in advance: absorb their signed contribution into b_i and vary only the tested edges. Thus the theorem is a local-gluing result for a chosen physical bank, requiring one spare value per forbidden wall, even with dependent comparison directions. It does not claim prescribed inequalities (only avoidance of equalities) or arbitrary target score realization.

Archive: balanced-clock spectral compression (PSD charge survives deletion), bordered null graph triangles (actual named conditions), chord-ranked gap tails and chromatic exponents (forbidden linear walls). The previous modular score threshold constructs prescribed residue classes by Hall; this complementary Gram theorem avoids finite real walls via positive symmetric-tensor products, even if no prescribed order was feasible.
