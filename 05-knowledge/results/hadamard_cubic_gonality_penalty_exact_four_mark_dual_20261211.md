# The cubic gonality penalty has a four-mark certificate and an exact quarter-grid term

The seminar's compatible-residue calculation reduced the next onset cost to
\[
 C=\min_{\deg Q\le2}\max_{i\in J}\left(w_i+|\lambda^2 i^3-Q(i)|\right),
 \qquad w_i=\lambda/2-\lambda i .
\]
Here \(J\) is the fixed marked-address set. This note solves that finite minimax exactly by four-mark witnesses and evaluates it eventually in closed form on the full integer interval.

For any four addresses \(z_0<z_1<z_2<z_3\) in \(J\), let \(L=z_3-z_0\), \(x=z_1-z_0,\ y=z_2-z_1,\ z=z_3-z_2\). Then \(C\) is the maximum of the individual costs \(w_i\) and the following four-mark costs:
\[
 \frac{\lambda^2 Lxyz}{2(x+z)}
 +\frac{\lambda}{2}-\lambda\left(z_0+\frac{Lx}{x+z}\right).
\]
In particular, for each fixed \(\lambda\ne0\), if \(J=\{0,\ldots,K\}\), then for all sufficiently large \(K\) (depending on \(\lambda\)),
\[
 C=\frac{\lambda^2 K^3}{32}
   -\left(\frac{\lambda}{2}+\frac{\lambda^2}{2}
         \operatorname{dist}(K/4,\mathbb Z)^2\right)K
   +\frac{\lambda}{2}+\mathbf1_{K\equiv2\ (4)}|\lambda|.
\]
For \(\lambda=0\), \(C=0\). There is no quadratic-order term, but the integer grid contributes at linear order and breaks a midpoint tie at constant order.

## Four coordinates are enough

A proposed budget with \(C\ge\max w_i\) is feasible exactly when the vector \((\lambda^2 i^3)\) lies within the box of half-widths \(C-w_i\) of the subspace of sampled quadratics. Finite-dimensional separation gives the condition
\[
 \left|\sum_i a_i\lambda^2 i^3\right|
 \le \sum_i |a_i|(C-w_i)
 \quad\text{for all }a\text{ annihilating }1,i,i^2 .
\]
Normalize \(\sum|a_i|=1\). In each sign orthant all relevant objectives are linear, and a vertex of the constrained simplex has at most four nonzero coordinates: with five or more, the three annihilation equations and the normalization still permit a nontrivial signed perturbation in both directions. No fewer than four supports a nonzero annihilator, by Vandermonde. On four addresses the annihilator is proportional to divided-difference weights \(\mu_i=1/\prod_{j\ne i}(z_i-z_j)\). Their cubic read is 1. Their signs alternate, and the positive and negative halves have the same total weight and the same weighted mean of the addresses. Directly summing the two positive weights gives
\[
 \frac1{\sum|\mu_i|}=\frac{Lxyz}{2(x+z)},\qquad
 \frac{\sum|\mu_i|z_i}{\sum|\mu_i|}=z_0+\frac{Lx}{x+z}.
\]
This proves the formula including missing or unevenly spaced addresses. With fewer than four marks only the individual costs are needed.

## Exact eventual evaluation

For fixed span \(L\), the cubic factor is at most \(L^3/32\), achieved at real gaps \(L/4,L/2,L/4\). This follows by writing \(xz\le(x+z)^2/4\) and maximizing \(y(L-y)\). The rounded quartet using endpoints \(0,K\) attains \(K^3/32-O(K)\) in the cubic factor, and the horizontal contribution is \(O_\lambda(K)\). Missing even one unit of span loses order \(\lambda^2 K^2\), so for fixed nonzero \(\lambda\) every maximizer eventually uses both endpoints.

Write \(x=K/4+u,\ z=K/4+v,\ y=K/2-u-v\). The cubic factor is exactly
\[
 \frac{K^3}{32}-\frac K8(u+v)^2
             -\frac{K y}{8(x+z)}(u-v)^2.
\]
Any optimizer must be within \(O_\lambda(K)\) of the cubic maximum, hence \(u,v=O_\lambda(1)\). Its linear-order loss is \(K(u^2+v^2)/4+O_\lambda(1)\), while its weighted mean of the addresses is \(K/2+O_\lambda(1)\). For large \(K\) the best \(u,v\) therefore each minimize the distance to an integer independently. If \(K\not\equiv2\bmod4\), they are equal and unique and the mean is exactly \(K/2\). If \(K\equiv2\bmod4\), choose opposite half-integer errors: both have the same cubic penalty as equal errors, but the weighted mean can be shifted by one in the favorable direction. This gains exactly \(|\lambda|\), proving the eventual formula. The finite four-mark formula needs no largeness threshold and also covers the initial cases where a different quartet wins.

The replay checks the finite quartet maximum by exact integer cross-multiplication on 306 ledgers with \(3\le K\le53\), at six signed integer or half-integer \(\lambda\)'s. Its eventual quarter-grid constants match the formulas above.
