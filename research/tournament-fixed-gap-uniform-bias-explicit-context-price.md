# An explicit context price restores exact contraction under uniform bias

The [context-price theorem](https://github.com/eliottcassidy2000/math/blob/7db49c6045c93b131507777e0bef4e43974a4d45/research/tournament-directed-port-context-prices-spectral-contraction.md) gives an increasing eigenfunction without a formula. When every compressed bond has the same positive rates r right and l left, an exponential of the prefix height makes the drift linear. This supplies exact prices and the true spectral gap for every active particle count k on an m-site path, even in the densities where every cut-only metric initially expands.

Put q=r/l, for r≠l, and Z_j=q^H_j. Write η_j for occupancy, so Z_(j−1)=Z_j q^(−η_j) and Z_(j+1)=Z_j q^η_(j+1). The generator at cut j, divided by Z_j, is

    l(q−1) η_(j+1)(1−η_j) − r(1−q^(−1)) η_j(1−η_(j+1)).

The coefficients l(q−1)=r(1−q^(−1)) are identical, so the mixed term cancels. Thus

    L Z_j = r Z_(j−1) + l Z_(j+1) − (r+l) Z_j.

The endpoint values are fixed at 1 and q^k. With weights w_j=(sqrt(l/r))^j sin(πj/m), the centered statistic

    F = sign(q−1) Σ_j w_j (Z_j−E_stationary Z_j)

satisfies L F=−λF, λ=r+l−2sqrt(rl)cos(π/m), by summation by parts on the centered equation with zero boundary. It strictly increases over each upward adjacent step. An upward hop at cut j from prefix height H to H+1 costs exactly w_j |q−1|q^H. Thus *one height at the moving cut* supplies the missing context; the whole configuration is unnecessary when the bias is uniform. As r→l, dividing by |q−1| recovers the symmetric linear prefix price.

For ordered starts, use the common-clock order-preserving coupling. The expected difference of F decays exactly as exp(−λt), and that difference equals the weighted path distance on comparable states. No other coupling can do better there, since F is 1-Lipschitz. Between arbitrary starts concatenate along a shortest initial path to get the same uniform upper contraction coefficient. Finally the extremal prefix profiles sandwich all starts; if their coupled chains have not coalesced, the difference of F is bounded below by the positive minimum adjacent increment on the finite state space. Their coalescence bound is O(exp(−λt)), so reversibility and the finite spectral decomposition exclude a slower eigenvalue. Because F attains λ, this proves the exact spectral gap as well. The formula is independent of k for 0<k<m.

This is a local atomic-hop clock. It does not assume that the other clocks can realize its moves, nor that a heterogeneous bias can be repaired using only this one-height price.
