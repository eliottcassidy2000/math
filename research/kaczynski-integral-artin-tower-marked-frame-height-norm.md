# Same-frame integral Artin comparison: explicit monomial basis and archimedean height bound

Extends [the sharp nested flat tower](https://github.com/eliottcassidy2000/math/commit/074953e12af92c48919f491b8b41cc9956663a43). Keep X_i=x_i^(a_i), G=product x_i, L_n=(X_i)^n, J^n=G^n L_n, C=(X_i-X_d:i<d), and A_n=Z[x_i]/(C^n+J^n). All x_i are marked in one frame. Fix the axis ordering once.

## An explicit integral monomial basis

The core basis is
    G^n product x_j^(r_j) X_j^(alpha_j), 0<=r_j<a_j, sum alpha_j<n.
The ith strip basis is
    (product_(j<i) x_j^n) x_i^e product_(j!=i) x_j^(r_j) X_j^(beta_j),
    0<=e<n, 0<=r_j<a_j, sum beta_j<n.
These are actual monomials with coefficient 1, not just ranks. Indeed the core exact sequence and the successive multiplication exact sequences in R/C^n give them by lifting the monomial bases of R/L_n and R/(C^n,x_i). In the latter quotient C^n specializes to the full degree-n ideal of the remaining X_j. The respective inclusions multiply by G^n and by the preceding axis powers, so the displayed lifts are an integral basis. Their count is exactly D_n.

Use the weight w(x_i)=1/a_i. Both C^n and J^n are homogeneous for this rational grading. Every basis monomial has weight <=B_n := n sum_i (1/a_i)+n+d. In particular every monomial of weight>B_n vanishes in A_n.

## Reduction with coefficient height linear in n

For any monomial m of weight W, its expression in that basis has integral coefficients of total absolute value <=3^(d W). Here is the explicit reduction.

If every exponent is >=n, divide off G^n and use the core basis or the zero relation L_n. Otherwise take the first deficient axis i, subtract the preceding x_j^n factors, and write the remaining monomial as x_i^e product_(j!=i) x_j^(r_j) X_j^(m_j). If N=sum m_j<n, it is already a strip basis monomial. If not, expand
    product X_j^(m_j) = product [(X_j-X_i)+X_i]^(m_j).
Discard any product of n or more difference factors (it lies in C^n). Re-expand the surviving difference factors to ordinary X_j and X_i monomials. The sum of absolute values of all coefficients is at most 3^N, because for each original factor there are one X_i term and two terms from X_j-X_i. Every resulting term has other-axis X-degree <n. If its x_i exponent remains below n it is a strip basis monomial; if it reaches n, the first deficient axis moves strictly forward. Previously satisfied axes remain >=n because their x_j^n prefixes were removed before expansion. If no axis is deficient use the core. All substitutions preserve W, and N<=W at each stage. At most d expansion stages occur along every branch, proving the bound. Thus the estimate is on a single explicit integral register and does not hide a change of basis at any level or prime.

## Compatible norm at infinity

On A_n tensor R take the quotient l1 norm of polynomials: infimum of the sum of absolute coefficients over all lifts of an element. It is a norm: the above reduction bound and the fact that all monomials of weight>B_n vanish imply
    3^(-d B_n) ||v||_(basis,1) <= ||v||_(quotient) <= ||v||_(basis,1).
Indeed the right inequality takes the basis representative, and the left follows by reducing any polynomial lift. This also establishes nondegeneracy without a completion argument. The quotient norm is submultiplicative (multiply polynomial lifts). The canonical projection A_(n+1)→A_n is contractive: any polynomial lift for the source serves as a lift for the target. Each marked parameter has norm <=1 at every level.

Use the same integral basis as a lattice at each finite prime, with its p-adic coordinate sup norm. Multiplication and transition matrices have integral entries and hence norm <=1 at every prime. In the archimedean monomial frame the logarithmic distortion is at most d B_n log 3=O(n) for fixed a_i,d; the rank D_n is of order n^d, and the number of independent hidden directions of order n^(d-1). For a product of two basis monomials, the coefficient l1 height bound is 2d B_n log 3. For a transition basis monomial from n+1, it is d B_(n+1) log 3. The marked lifts themselves use no re-marking and no denominators.

This is an explicit local adelic norm/lattice family with compatible quotient maps. The norm controls a per-vector/operator coefficient budget, not the aggregate determinant covolume (which may scale with the rank) or the stronger global arithmetic inequality required for absolute shtuka. The distinction is essential: local multiplicity now grows polynomially without a comparable per-vector logarithmic height charge, but it does not by itself supply the missing arithmetic positivity.
