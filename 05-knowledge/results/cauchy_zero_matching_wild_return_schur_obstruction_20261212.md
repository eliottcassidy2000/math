# A wild twin return suppresses the first free dyadic digit

2026-12-12. [Fermat's higher Schur-digit theorem](fermat_zero_forest_all_higher_dyadic_schur_digits_20261212.md) gives three free bits per level for a six-vertex zero matching with no return constraint, and uses averaging for odd-order returns. The simultaneous swap of all three missing pairs is an explicit wild (order-two) counterexample to extending that averaging statement: it acts **trivially** on the binary residual space, yet fixes the entire first nominally free digit to zero. The higher even Smith valuation has a one-bit geometric tail.

## Setup and claim

Index vertices as three ordered pairs, labeled cyclically \(i=0,1,2\). The within-pair entries are zero. Require a balanced odd-weight skew field over \(\mathbb Z_2\) to be fixed by the involution swapping the twins of every pair simultaneously. Each forward cyclic cross block must be
\[
\begin{pmatrix}a_i&b_i\\b_i&a_i\end{pmatrix},
\qquad a_i\equiv1,\quad b_i\equiv-1\pmod4 ,
\]
fixing the checkerboard base modulo 4. The reverse block is its negative transpose. Put \(p_i=(a_i+b_i)/2,\ m_i=(a_i-b_i)/2\). Balance says \(p_i=p\) is common to the three cyclic blocks; \(p\in 2\mathbb Z_2\), and \(m_i\equiv1-p\pmod4\) for each \(i\). Conversely every such \(p,m_i\) gives an admissible field.

If \(p\ne0\), the Smith valuations of the full six-by-six matrix are
\[
0,0,\quad v_2(p)+2,\ v_2(p)+2,\quad \infty,\infty.
\]
If \(p=0\), its rank is two. In particular the first allowed finite even exponent is **3**, not 2. Under normalized Haar measure on the fixed mod-4 return lifts, \(\Pr(v\ge3+r)=2^{-r}\) for \(r\ge0\).

## Proof

Over \(\mathbb Q_2\) the pair-sum and pair-difference rails are orthogonal, with three-by-three skew matrices of weights \(2p,2p,2p\) and \(2m_0,2m_1,2m_2\) in the cyclic order. Each nonzero rail has rank two, and the second is always nonzero. Over \(\mathbb F_2\) the zero-matching formula gives rank two; this fixes the first Smith pair as unit entries.

The ideal of four-by-four principal Pfaffians is unchanged by integral congruence (they are the coefficients of the exterior square of the alternating form). The usual alternating unit-pivot elimination, followed by choosing a minimal-valuation remaining entry and repeating, gives paired Smith factors. Thus the valuation of this four-Pfaffian ideal is the next paired Smith exponent. A four-set consists either of two whole pairs, or one whole pair plus a vertex from each of the others. In the first case the Pfaffian is, up to sign, \(a_i^2-b_i^2=4pm_i\). In the second, writing the blocks from the full pair to the other two with their appropriate orientation signs, the Pfaffian is a difference of products of \(p\pm m_i\). Up to sign it is \(2p(m_j\pm m_k)\): the products \(p^2\) and \(m_jm_k\) cancel because the two vertices of the full pair exchange the signs of all difference terms. This is divisible by \(4p\). Hence the ideal is exactly \((4p)\), proving the formula. The parameters \(p/2\) and \((m_i+p-1)/4\) independently range over \(\mathbb Z_2\), which gives the tail.

## Why this is an invariant-digit obstruction

The unmarked binary kernel has the three pair-constant directions and the checkerboard direction, and the divided form lives on their quotient by the global all-ones line. The involution fixes each pair-constant vector and adds the all-ones vector to the checkerboard vector: it is therefore identity on that quotient. Every binary alternating form is invariant. But after a unit pair is split off, the Schur residual matrix is divisible by 8. Indeed its nonzero entries generate the four-Pfaffian ideal by the same congruence, and \(p\) is even. Thus \(S/2\) is divisible by 4 and its mod-4 digit vanishes, even though the mod-4 baseline with no return allows all three bits in that digit. This is an exact failure of wild fixed-digit descent, not a statement about the finite ±1 palette or an absolute shtuka.

Same session archive draws: [March seam involution](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469), [June exact defect](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df), and [September exact boundary](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc). Here the sum/difference rails diagonalize only after passing to \(\mathbb Q_2\); the integral obstruction is measured in the original coordinates by marked Pfaffians.
