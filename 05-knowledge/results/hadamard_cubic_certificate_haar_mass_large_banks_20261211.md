# Four active marks give the exact cubic Haar mass for long compatible banks

Combine the [second-scale compatible-shear Haar polytope](kaczynski_compatible_shear_bank_second_scale_haar_onset_20261211.md) with the [exact four-mark minimax](hadamard_cubic_gonality_penalty_exact_four_mark_dual_20261211.md). For fixed nonzero \(\lambda\) and all large \(K\), the winning quartet \(0,z_1,z_2,K\) is unique. Write \(x=z_1,\ y=z_2-z_1,\ z=K-z_2\). Let \(C_K\) be the exact compatible-bank penalty. If the dimensionless budget is \(1+(C_K+\epsilon)/D\), there is an \(\epsilon_\lambda>0\), independent of large \(K\), for which
\[
 \lim_{D\to\infty}D^6\Pr(\text{all }K+1\text{ pencils distinct and short})
 =
 \frac{2(x+z)^3(x+y)(y+z)}
      {3\zeta(2)K^2(xyz)^2}\ \epsilon^3
 \quad(0\le\epsilon<\epsilon_\lambda).
\]
In particular the cubic coefficient is asymptotic to \(48/(\zeta(2)K^3)\). This is the \(D\)-first Haar limit: the formula is uniform in the indicated \(\epsilon\)-interval for that limiting polytope, not a finite-\(D\) relative estimate at shrinking \(\epsilon\).

## General unique-certificate coefficient

Write \(w_i=\lambda/2-\lambda i\), \(f_i=\lambda^2 i^3\), and use coefficients of one quadratic \(Q\) as three coordinates of the limiting polytope \(|f_i-Q(i)|\le s-w_i\). These coordinates have density \(1/(2\zeta(2))\) in the second-scale law. Indeed changing the earlier coordinates \((u_0,u_1,w)\) to the three coefficients in \( (1-i)u_0+i u_1+i(i-1)w\) has determinant one; fixed lower coefficients of the cubic do not change the density.

More generally, for a finite bank, suppose \(C>\max_i w_i\) and a unique quartet maximizes the certificate. Write
\[
 \mu_i=\frac1{\prod_{j\ne i}(z_i-z_j)},\quad S=\sum_i|\mu_i|,\quad
 \Delta=\prod_{i<j}(z_j-z_i)
\]
on that quartet. The unique minimizing quadratic saturates the four interval bounds with the signs \(\operatorname{sgn}\mu_i\), because its cubic residual has divided difference \(\lambda^2>0\). Three of those equalities determine the quadratic uniquely. No other mark can be tight. To see this last fact, the four signed evaluation rows at the optimum form a positive dependence and span \(\mathbb R^3\), so their positive cone is all of \(\mathbb R^3\). For any extra mark, the negative of its evaluation row with the sign of its residual is a nonnegative combination of at most three of the quartet rows. No fewer suffice by Vandermonde. Thus an extra tight mark would make another maximizing quartet.

At \(s=C+\epsilon\), let \(l_i=s-w_i-\operatorname{sgn}(\mu_i)(f_i-Q(z_i))\) be the four inward slacks. The divided-difference constraint is
\[
 l_i\ge0,\qquad \sum_i|\mu_i|l_i=S\epsilon .
\]
For small enough \(\epsilon\) the opposite bounds and all other marks are inactive, leaving exactly this tetrahedron. The Jacobian from the quadratic coefficients to the first three \(l_i\)'s is the Vandermonde determinant on those three addresses. Multiplying it by \(|\mu_0\mu_1\mu_2|\) gives \(1/\Delta\). Thus the volume in coefficient coordinates is \(S^3\Delta\,\epsilon^3/6\), and the limiting Haar coefficient is \(S^3\Delta/(12\zeta(2))\). This also recovers the four-consecutive-mark cubic coefficient \(64/(27\zeta(2))\) when that quartet beats the single endpoint costs.

## Why the cube remains exact on a fixed surplus interval as \(K\) grows

For the full interval and fixed \(\lambda\ne0\), the eventual four-mark calculation gives a positive uniform gap between the largest and second-largest quartet certificates. Missing an endpoint loses order \(K^2\); with both endpoints a rounding pair not individually nearest loses order \(K\); when both roundings tie at \(K\equiv2\pmod4\), the unique favorable opposite rounding beats its nearest competitors by at least \(|\lambda|\). The gap to any single horizontal cost also grows.

Let \(j\) be an extra mark and use the above positive-cone argument on its signed evaluation row, whether or not it is tight. In the resulting quartet certificate, the only possible slack comes from mark \(j\); if its normalized dual weight is \(\theta\le1\), the certificate lies at most \(\theta\) times that slack below \(C_K\). Hence every extra mark has a uniform positive slack. On the winning quartet all ratios \(S/|\mu_i|\) stay bounded because its scaled addresses approach \(0,1/4,3/4,1\). Its opposite bounds are far away. The simplex therefore changes the residual at its first three addresses by \(O(\epsilon)\), and Lagrange interpolation on those separated scaled addresses changes every remaining residual by \(O(\epsilon)\) uniformly in \(K\). This proves the existence of a common \(\epsilon_\lambda\).

Finally on the winning quartet
\[
 S=\frac{2(x+z)}{Kxyz},\qquad
 \Delta=Kxyz(x+y)(y+z).
\]
Insert these in the general coefficient to obtain the displayed exact expression. As the scaled quartet approaches its quarter positions, \(S\sim32/K^3\) and \(\Delta\sim9K^6/512\), giving the constant \(48/\zeta(2)\).
