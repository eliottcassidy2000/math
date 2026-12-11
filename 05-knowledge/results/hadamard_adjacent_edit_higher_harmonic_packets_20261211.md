# Higher harmonic power separates into exact two-edge hole modes

The [first-harmonic read](https://github.com/eliottcassidy2000/math/commit/d0b814ecdeb5f29a31fd204bea9a794e3dda0026) is the slowest shape mode. For higher harmonics the same alternant idea no longer gives one mode, but it gives an exact finite packet of modes. The result identifies means and the complete time autocovariance of the power observable in the stationary forever-surviving process, as well as its endpoint mean.

Fix n,k with 2≤k≤n−2, and let 1≤r≤floor(min(k,n−k)/2). Put κ=2π/n, G=(g_0,...,g_(k−1)) with g_i=i−(k−1)/2, and p_r(H)=∑_(x∈H)e^(iκrx). Set A=k+sin(kπ/n)/sin(π/n). Write π for the squared-chord stationary law and ν for the one-chord endpoint law.

## Exact packet on the middle of a plateau

Multiplying the ground alternant by p_r raises a column frequency by r and adds the resulting determinants. Only the r highest columns can be raised without a repeated column. Then multiplying by the conjugate lowers a frequency by r. For each raised column j there is one reversal, which restores the ground, and r other moves, lowering one of the r lowest columns i. All other lowerings hit an occupied frequency. The range assumption keeps these left and right blocks disjoint and prevents collisions modulo n at the two outside edges.

There are therefore exactly r² distinct non-ground alternants in the expansion of |p_r|²−r, with coefficients of absolute value one. For the pair (i,j), the sign after sorting is (−1)^(i+k−1−j). Those excited wedges are mutually orthogonal, and division by the ground vector is unitary from normalized Fourier wedges to L²(π). Hence

    E_π |p_r|² = r,       Var_π(|p_r|²)=r².

Their Doob eigenvalues are

    γ_(ij) = 1 + [(e^(iκr)−1)e^(iκg_j) + (e^(−iκr)−1)e^(iκg_i)]/A,
    0≤i<r,  k−r≤j<k.

The exact stationary autocovariance after t updates is ∑_(i,j) γ_(ij)^t (equivalently its real part; the values pair by conjugation). In particular r=1 gives one real mode, and r>1 resolves the shape power into several potentially oscillatory modes without estimating a phase numerically.

## Endpoint mean: only reflected pairs survive

For integration against ν, each ratio of excited alternant to ground vector sums to the ratio of their discrete Pfaffians. Every non-symmetric excitation vanishes: the centered frequencies have unchanged integer/half-integer twist, and the Pfaffian pairs only opposite frequencies, with a zero singleton if k is odd. The frequency span under the stated range ensures no additional pairing by a nonzero multiple of n. The symmetric excitation has i=k−1−j, so its coefficient is positive. It replaces precisely one cotangent factor in the ground normalizer. Thus

    E_ν |p_r|² = r + ∑_(j=k−r)^(k−1)
             cot(π(g_j+r)/n) / cot(πg_j/n).

This includes the earlier first-harmonic cotangent ratio. For fixed k,r and n→∞, the surcharge tends to ∑_j g_j/(g_j+r). At fixed positive density away from 0 and 1 and fixed r, it tends to r, so the endpoint mean is asymptotically twice the middle mean for every one of these low harmonics.

Direct sums over all hole sets for n=4,...,14 and every allowed k,r reproduced both means and the middle variance. The argument is for the canonical adjacent edit at fixed rank, not a rank-tail comparison for other slices.
