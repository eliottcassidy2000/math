# Exact microscopic price of total grid disagreement

[The flat cut ledger](https://github.com/eliottcassidy2000/math/blob/4d657e8ac65a909e7bca3983c96be8d6f2312e51/research/hadamard-erdos935-diamond-grid-locking-quadratic-metric.md) separates crossing, centering and widths. [Hardy's smooth profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/76b7b90a9c4947b295db2d5a10e194719b7927dc/abstract-concepts/erdos935-diamond-quantile-cut-deficit-and-gilbreath-swap.md) give a parabolic optimum for small drift. Here is the sharp law for all limiting discrepancies, allowing disconnected and randomized banks and optimal relabeling.

For the full-assignment flat quadratic model let \(D\) be distortion and \(L_M\) total labelwise \(L^1\) discrepancy from the uniform grid minimized over permutations. The least limiting \(M^4(D-1/(12M^2))\) at \(L_M\to L\) is
\[
 \mathcal E(L)=
 \begin{cases}
 3L^2/4,&0\le L\le 2/3,\\
 1/[9(1-L)],&2/3<L<1.
 \end{cases}
\]
At \(L\ge1\) no bounded scaled excess is possible. The transition \(2/3\) is where the parabolic phase first hits half a cell. Above it the optimizer spends a positive interval at half phase.

## From arbitrary assignments to a phase function

Order the means, sort into consecutive mass-matched intervals (cuts \(b_i\)) and use the cut ledger. If scaled excess is bounded, the widths satisfy \(\sum(M\lambda_i-1)^2=O(M^{-1})\); the means are within \(O(M^{-3/2})\) of the sorted interval midpoints, so adjacent means are separated by \((1-o(1))/M\). The cut penalty and Cauchy–Schwarz then show that replacing the original bank by the sorted hard partition costs \(O(M^{-1})\) in aggregate \(L^1\). This also changes the minimized discrepancy by at most that much.

Interpolate \(u_M(i/M)=M(b_i-i/M)\) linearly. Its endpoints vanish, and \(\int|u_M'|^2=M\sum(M\lambda_i-1)^2\). After subselection \(u_M\to u\) uniformly and weakly in \(H^1\). The cubic width term gives liminf scaled excess at least \(\frac14\int|u'|^2\), as \(\max|M\lambda_i-1|=o(1)\). Conversely a Lipschitz phase \(u\) with zero endpoints inserted at the cuts, with actual interval midpoints as means, attains equality. This covers the optimizers below.

## Optimal reassignment wraps the phase

For any such uniformly convergent sequence,
\[
 L_M\longrightarrow 2\int_0^1\operatorname{dist}(u(t),\mathbb Z)\,dt .
\]
Indeed a translated interval of unit grid width with phase \(u\) has maximal overlap \(1-\operatorname{dist}(u,\mathbb Z)\) with any grid cell. For a varying phase the rescaled widths are \(1+o(1)\), so this gives the upper bound on overlap after summing. For the converse, partition rank space into finitely many short blocks on each of which \(u\) varies by at most \(\epsilon\). In each block match by the nearest integer shift to a reference phase; discard the O(1) indices at its edges whose shifted targets leave the block. All these partial bijections can be completed to a permutation. Overlap is within \(O(\epsilon)+o(1)\) of the pointwise best. Then let \(\epsilon\) tend to zero.

## Obstacle solution

Replace \(u\) by \(v=\operatorname{dist}(u,\mathbb Z)\), which preserves \(L=2\int v\), fixes the endpoints at zero, and cannot increase Dirichlet energy. The minimization is thus over \(0\le v\le1/2\) with fixed integral. For \(L\le2/3\) the free parabola \(3Lt(1-t)\) lies below the obstacle, and its energy divided by four is \(3L^2/4\).

For \(L>2/3\), set \(a=3(1-L)/2<1/2\). On \([0,a]\) use \(v(t)=(1-(1-t/a)^2)/2\), keep \(v=1/2\) on \([a,1-a]\), and reflect. Its integral is \(1/2-a/3\) and the energy divided by four is \(1/(6a)\). To verify optimality, let \(w\) be any competitor. In the energy difference the cross term \(\int v'(w-v)'\) equals \(a^{-2}\int_{\text{two end arcs}}(w-v)\), with no corner term because the arc derivatives vanish on the plateau. Its value is nonnegative: \(\int(w-v)=0\) and \(w-v\le0\) on the plateau. The remaining term is a square. Finally \(L=1\) would require \(v=1/2\) everywhere despite its zero endpoints, impossible for an \(H^1\) phase.

This is the flat surrogate's complete cell-scale law. The entropy problem on a compact window has [the same energy for consecutive smooth perturbations](https://github.com/eliottcassidy2000/math/blob/374f96b4eeb87a4efd181cbe25acbdb86e3e67fd/research/euler-erdos935-diamond-compact-microscopic-phase-energy.md); its general disconnected case and the noncompact default tails are not included here.
