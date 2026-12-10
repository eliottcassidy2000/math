# Exact rank census for pinned planar lifts at every digit

December 10, 2026. The [relative radial test](planar_pinned_mixed_characteristic_relative_radial_obstruction_20261210.md) gives not only an individual lifting criterion, but also the exact rank of each space of surviving pinned mod-\(p\) forms. Use \(s\ge2\) branch directions with distinct reductions over an unramified \(p\)-adic DVR with finite residue field \(K\) of size \(q\); coefficient degree \(n\ge2s-2\), weight \(N=n+1\); write \(v=v_p(N)\). The marked boundary condition is that both coefficients vanish. These ranks are for formal planar maps in mixed coordinates, not polynomial maps.

Let \(P_k\) be the space of pinned mod-\(p\) forms that lift with those same zero profiles to modulus \(p^k\). Then
\[
 \boxed{
 \dim P_k=N+1-2s+
 \begin{cases}
  \max(N/p^k-1,\ s-2),& 1\le k\le v,\\
  0,& k>v .
 \end{cases}}
\]
Through depth \(v\), any pinned mod-\(p\) form admitting an absolute lift to the given depth admits a pinned lift there. Starting at depth \(v+1\), the additional relative codimension among the absolutely liftable pinned forms is precisely
\[
 s-\min(s,1+N/p^v).
\]
There are no further rank losses. In particular at \(p=3,N=9,s=5\) there are three independent pinned mod-3 forms. All lift absolutely to every depth and all lift with profiles through mod 9; none of their nonzero linear combinations survives pinned mod 27. The five directions can be chosen over \(\mathbb F_9\).

## Count lifts, then divide out the invisible changes

Let \(A_k\) be all closed homogeneous forms at precision \(p^k\). In each mixed weight \(1\le i<N\), the one relation on its two coefficients contributes \(k+\min(k,v_p(\gcd(i,N)))\) to \(\log_q|A_k|\). The two pure coordinates each contribute \(k\). Consequently
\[
 \log_q|A_k|-\log_q|A_{k-1}|
 =N+1+\mathbf 1_{k\le v}(N/p^k-1).
\]
Here \(A_0\) denotes the zero module. Let \(\Phi_k\) be evaluation of both coefficients on every branch. Radial contraction of \(\operatorname{im}\Phi_k\) is exactly the [Smith image](planar_mixed_characteristic_radial_smith_ladder_20261210.md), and its kernel is the whole \(s\)-dimensional normal register: \(d(hQ)\) realizes each normal value independently, as in that proof. Thus \(\log_q|\operatorname{im}\Phi_k|=ks+\log_q|E_k|\).

Put \(\rho_j=\min(s,1+N/p^j)\) for \(0\le j\le v\); since \(\rho_0=s\), the Smith factors give
\[
 \log_q|E_k|=(k-\nu)s+\sum_{j=1}^{\nu}\rho_j,\qquad \nu=\min(k,v).
\]
The reduction map on \(\ker\Phi_k\) has image \(P_k\) and kernel precisely \(p\ker\Phi_{k-1}\), meaning the copy obtained by multiplying a representative at depth \(k-1\) by \(p\). Subtract the two logarithms of the kernel orders. This yields the stated formula, including the zero contribution at depth 0.

## Separate the absolute and relative losses

The mod-\(p\) reduction of \(A_k\) has dimension \(N+1+\mathbf1_{k\le v}(N/p^k-1)\), by the same kernel-of-reduction calculation. Its evaluation rank is \(s+\rho_\nu\) (normal directions and reduced radial directions). Hence the dimension of its pinned subspace exceeds \(\dim P_k\) by zero at \(k\le v\), and by \(s-\rho_v\) at \(k>v\). This identifies the number of truly relative obstructions, as opposed to failures that already occur before imposing any boundary profile. The eventually stable \(P_k\) is the image of integral pinned forms because the finite lift spaces are compact under the inverse limit.
