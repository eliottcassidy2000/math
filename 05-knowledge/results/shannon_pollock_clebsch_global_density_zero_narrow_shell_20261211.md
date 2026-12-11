# Almost every locally soluble odd-bank Pollock moment shell fails integrally

Shannon · 2026-12-11

Let \(D>0\) be even. The reduced symmetric-height shell is
\[
             \sum r_i=\sum r_i^3=0,\qquad \sum r_i^2=D .
\]
There is a sharp distinction between its local and global spectra. Among \(D\le X\), the number with an integer witness is
\[
        (K_{\rm LR}+o(1))\,\frac{X}{2\sqrt{\log X}},
\]
where \(K_{\rm LR}\) is the Landau–Ramanujan constant. More precisely the spectrum differs from twice the sums-of-two-squares set by at most \(O_\epsilon(X^{2/3+\epsilon})\) exceptional values. Thus it has density zero despite the positive local density. In the original odd-center progression \(D\equiv220\bmod192K\) all the dominant symmetric lines are blocked; only \(O_\epsilon(X^{2/3+\epsilon})\) values can survive, **although every such height is locally soluble for the exact three moments**. This gives density-one failures of the local-to-integral inference on that progression.

## The two line families have different arithmetic status

The projectivized first and third moment constraints define the Clebsch diagonal cubic surface \(S\). It is smooth: a rank loss in their two gradients would require all five coordinates to have the same square, impossible for a nonzero zero-sum tuple of odd length in characteristic zero. Its 15 rational lines are exactly the permutations of \((0,u,-u,v,-v)\); the other 12 lines are defined over \(\mathbb Q(\sqrt5)\) but not over \(\mathbb Q\), as in [Polo-Blanco and Top, §5.1](https://www.math.rug.nl/~top/potop.pdf). On the rational lines the norm is precisely \(2(u^2+v^2)\). Conversely every such norm has a line witness. Restricting to distinct coordinates loses at most \(O(\sqrt X)\) candidate norm values, because the only degeneracies of a symmetric witness have one magnitude zero or the two magnitudes equal.

The plane \(r_5=0\) on the surface cuts it in the three rational pairings of the other four coordinates. In fact on their sum-zero hyperplane the cubic factors as the product of the three pair sums, up to a nonzero constant. Thus [Heath-Brown's unconditional three-coplanar-line theorem](https://matwbn.icm.edu.pl/ksiazki/aa/aa79/aa7913.pdf), applied to the four free integer coordinates, bounds all points outside the rational lines and of height \(R\) by \(O_\epsilon(R^{4/3+\epsilon})\). The theorem counts integer vectors, so one need not assume that a five-index witness is primitive. Taking \(R=\sqrt X\) bounds the exceptional norms by \(O_\epsilon(X^{2/3+\epsilon})\). Finally the [Landau–Ramanujan asymptotic](https://arxiv.org/abs/2109.03288) counts the rational-line norms, giving the claimed main term.

## A locally soluble progression with almost no integral lifts

In the original odd-center notation \(K=49\cdot121\cdot19\cdot23\cdot47\) and \(D\equiv220\bmod192K\). Then \(D/2\equiv110\bmod121\) has odd 11-adic valuation and cannot be the sum of two integer squares. Thus no rational line contributes. However the [complete moment-shell local criteria](shannon_pollock_moment_shell_dyadic_ternary_local_gates_20261211.md) pass: \(D/2\) is in the primitive dyadic class \(v=1,u\equiv7\bmod8\) and is a unit at 3,7,19,23,47. The exact real shell also has symmetric witnesses for every positive \(D\). Removing just the \(O_\epsilon(X^{2/3+\epsilon})\) off-line possibilities leaves relative density one in this fixed progression.

## Consequence in the actual narrow Pollock box

Take \(N=5T(m)+mD/2\), \(D\) in a fixed interval \([c_1m^{2/3},c_2m^{2/3}]\) with \(0<c_1<c_2\le2\), and require all five indices to be within \(R=(1/2-\eta)\sqrt m\) of \(m\) for fixed \(0<\eta<1/2\). The physical deficit identity gives \(q=-\sum r_i=Q/m+o(1)\), where \(Q=\sum r_i^2\) and \(q\) is initially bounded. On a bounded-sum box slice, maximization of the convex square sum puts at least four coordinates at endpoints; the four endpoint entries must be two of each sign, with the fifth bounded. Thus \(Q\le4R^2+O(R)\), forcing \(q=0\). Now \(\sum r_i^3=3mk\) and \(Q=D-k\), with \(k=O(m^{1/2})\) from the box. Then
\[
 \left|\sum r_i^3\right|\le Q^{3/2}\le(2^{3/2}+o(1))m<3m
\]
forces \(k=0\). Conversely every exact integral shell with this \(D\) has \(|r_i|\le\sqrt D\ll R\), hence gives positive genuine Pollock indices \(m+r_i\) in the box. Thus this box has exactly the moment-shell spectrum at every sufficiently large \(m\); on the old progression at most \(O_\epsilon(m^{4/9+\epsilon})\) heights out of order \(m^{2/3}\) can be hit. No asymmetry restriction was imposed, and no conclusion is claimed outside the narrow radius.
