# Reciprocal repair of the anonymous Gilbreath crown is an integral border

Follow-up to the [one-cell classification](https://github.com/eliottcassidy2000/math/blob/f130ae30d2f9bebbcab3f2d52568b9536a272d57/research/euler-gilbreath-crown-all-single-cell-toggles.md). Let S(a,b) be strict compatibility of two inventories of K sites in m colors. Suppose m≥3 and K≥4. Set r=mK and D=mK(K+1)/2−K². For any pure inventory p and any mixed inventory a, toggle both (p,a) and (a,p). Then the new Smith form consists of exactly r+1 unit factors and zeros. There is no dependence on which color or which mixed inventory was chosen, or on whether the two cells were originally 0 or 1.

At eight sites and three colors, one asymmetric toggle takes (rank, torsion) from (24,44) to (24,1); the reciprocal toggle takes it to (25,1). Two physical cell edits are necessary and sufficient for a transpose-symmetric Boolean repair with no torsion at this size: a single symmetry-preserving toggle must be diagonal, and by the one-cell classification either changes 44 by one or adds a unit while retaining 44.

## Integral calculation

Use an integral congruence to split S as C ⊕ 0, where C is an invertible symmetric r×r integer matrix with |det C|=D. This is possible because the integer kernel is saturated and S is symmetric. The pure vector transforms as (u,0). The mixed vector's bottom component is primitive by the signed hexagon (or four-color square) witness. Change the complement basis to put that component on one unit axis and shear the core basis by that axis to remove the mixed vector's core component. This congruence changes neither S nor the pure vector. Consequently the edited core is

    [ C      εu ]
    [ εu^T   0  ],

where ε is ±1. All other rows and columns are zero.

To evaluate u^T C^(−1)u, solve Sx=e_p rationally. Let v be the total of x, m_i(j) its marginal counts, and F_i(s)=sum_{j>K−s}m_i(j). If p=Ke_h, then v−sum_i F_i(b_i)=1[b_h=K]. The common-affine argument applied to F_i(s)+1[i=h and s=K] gives F_i(s)=λs−1[i=h and s=K] and v=Kλ. Taking adjacent differences gives m_i(K)=λ, m_i(0)=1[i=h], m_i(1)=λ−1[i=h] and m_i(j)=λ for 2≤j≤K. The combined first moment is K v, so Dλ=1. Since the inventory p is exactly the event b_h=K, its coefficient x_p=m_h(K)=1/D. Thus u^T C^(−1)u=1/D. The Schur complement now makes the bordered determinant ±1.

In circuit language, gluing the directed correction to its reverse is not the same as adding its scalar effect twice: it creates one integral axis with self-interaction supplied entirely by the old block. This is a finite support-table theorem, not a proof that such a measurement can be obtained from consecutive primes.
