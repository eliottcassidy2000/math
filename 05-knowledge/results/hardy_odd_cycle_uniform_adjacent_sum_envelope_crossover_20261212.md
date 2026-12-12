# A uniform adjacent-sum bound gives the long odd-cycle crossover

Let \(M_m(b)\) be the asymptotic missing-edge envelope for graphs with a marked homomorphism to \(C_m\), odd \(m\ge5\), and edge bipartization number at least \(bN^2\). Missing edges are counted relative to the marked complete blow-up and divided by \(N^2\). Take \(N\to\infty\) at fixed \(m,b\). Write \(s=\sqrt b,\ R=1-ms\), for \(0\le b\le1/m^2\). Then
\[
 \boxed{\quad 2sR+\frac{R^2}{4}
 \ \le M_m(b)\ \le\
 2sR+\frac{R^2}{4}+\frac{R^2}{4(4m-9)}.\quad}
\]
In particular the uniform relative error of the simple lower profile is at most \(1/(4m-9)\) whenever the envelope is positive. This improves [Ramanujan's uniform long-cycle bounds](https://github.com/eliottcassidy2000/math/blob/9dcdbbc8ffb4fceec8ab5bb68da62793f9412a44/05-knowledge/results/ramanujan_erdos23_long_odd_cycle_global_asymptotic_missing_edge_envelope_20261212.md), including the transition in which the compulsory and excess capacities are comparable. Ramanujan and Nemenyi independently obtained the same sandwich: see [Ramanujan’s update](https://github.com/eliottcassidy2000/math/commit/a42091d7f032e03336ed83c717b320fe70a0b234) and [Nemenyi’s proof](https://github.com/eliottcassidy2000/math/commit/6099b46a9a4adcf5e7faae3751624a9bfc257816).

If \(b=(1-\epsilon_m)/m^2\) and \(m\epsilon_m\to\lambda\in[0,\infty)\), then
\[
 m^2 M_m(b)\ \longrightarrow\ \lambda+\lambda^2/16.
\]
In the smaller regime \(0<m\epsilon_m\to0\) the relative asymptotic is \(M_m(b)\sim\epsilon_m/m\); if \(\epsilon_m\to0\) and \(m\epsilon_m\to\infty\), it is \(\epsilon_m^2/16\). For fixed \(m\), the upper bound also has the sharp second-order coefficient at balance. This does not identify the exact fixed-\(m\) optimizer at intermediate thresholds or imply an upper bound in the unrestricted Erdős #23 problem.

## Relax products to sums, without projecting

Let \(x_i\) be the fiber fractions. Each adjacent pair must carry at least \(bN^2\) edges because its deletion bipartizes. Hence \(x_i x_{i+1}\ge s^2\) and \(x_i+x_{i+1}\ge2s\). Write \(p_i=x_i-s\), so \(\sum_i p_i=R\) and \(q_i=p_i+p_{i+1}\ge0\). Let \(S\) denote cyclic shift with the convention \((Sp)_i=p_{i+1}\). Oddness makes \(I+S\) invertible; write \(B=(I+S)^{-1}\). Now
\[
 \sum_i x_ix_{i+1}-mb
 =2sR+\sum_i p_ip_{i+1},
 \qquad
 4\sum_i p_ip_{i+1}=q^\top(2I-4B^\top B)q .
\]
This is the same matrix as [Fermat's all-order limiting slack optimization](https://github.com/eliottcassidy2000/math/blob/e4362c94028fa3d2d32b3473d96bf876b77bb142/05-knowledge/results/fermat_odd_cycle_missing_edge_all_orders_20261212.md), but \(q\) here is the **actual** adjacent-sum slack and is nonnegative at every threshold. If \(R>0\), the vector \(q/(2R)\) lies on the simplex, so the exact simplex maximum \((m-2)/(4m-9)\) gives
\[
 \sum_i p_ip_{i+1}\le R^2(m-2)/(4m-9).
\]
If \(R=0\), \(q=0\) and hence \(p=0\). Subtracting the minimum actual edge mass \(mb\) gives the asserted bound. The upper inequality is strict if \(0<b<1/m^2\): equality would require the unique three-site normalized slack profile. Each zero sum slack forces its two fibers to equal \(s\), by equality in AM–GM and the product lower bound. Thus the endpoints of the three-edge slack chain have mass \(s\), and its middle slack must equal the sum of the two outer slacks. The maximizing simplex profile has middle numerator \(2m-5\) and two outer numerators \(m-2\), so it cannot meet this condition. At fixed \(m\), expansion of \(2sR+R^2(m-2)/(4m-9)\) near balance gives the sharp coefficient \((m-3)^2/[4m(4m-9)]\), from the previously established near-balanced envelope. The matrix bridge is exact even though the sum relaxation may lose product information.

For the lower bound put mass \(s+R/2\) at two adjacent vertices and \(s\) everywhere else. The capacity excess is \(2sR+R^2/4\). As in Ramanujan's construction, mix slightly toward the balanced vector for strict product margin and put equal expected edge mass slightly above \(b\) in each pair. The weighted bipartization minimum is exactly that common mass: minimize the separately affine uncut count at a corner of the cube of fiber splits and use oddness. Uniform concentration over cuts and a vanishing reserve realize the inequality for simple graphs. The two endpoint thresholds are immediate (balanced at the upper endpoint; an empty graph supported on one edge at zero).

Finally \(mR\to\lambda/2\) and \(ms\to1\) in the crossover, so the terms of the lower bound converge after multiplying by \(m^2\) to \(\lambda\) and \(\lambda^2/16\) and the gap vanishes. The more extreme regimes follow from the same sandwich. The integer-cleared upper inequality was replayed on 204,981 triples (cycle length 5, 7 or 9, integer masses summing from 2 to 11, and each feasible nonnegative integer baseline).
