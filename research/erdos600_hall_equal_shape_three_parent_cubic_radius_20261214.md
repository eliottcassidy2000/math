# Equal-shape triple exits already give a cubic gauge radius

The [two-parent uncrossing theorem](https://github.com/eliottcassidy2000/math/blob/8dd94aab87756e0ac8dd08984b32750098c910e4/research/erdos600_hall_two_parent_gauge_degree_uncrossing_20261214.md) bounds the degree of the equal-shape gauge radius by \(n-1\) on \(n\) parents. This is false as soon as ternary exits are allowed: a positive integer instance on three parents has gauge radius of degree 3, without using unequal prescribed row shapes.

Use three rows with physical coefficient matrix
\[
 C=\begin{pmatrix}11&20&40\\40&10&20\\20&40&10\end{pmatrix}.
\]
A proxy chooses one shared gauged coefficient \(s_e\) on each row. For a positive gauge \(\mu\), write its gauged column load as \(L_i=\sum_e|C_{ei}\mu_i-s_e|\), so physical column error is \(L_i/\mu_i\).

Let \(\alpha\) be the unique root in \((29,30)\) of \(f(x)=(x-30)^3+(x-30)^2+1200(x-30)+400\), and set \(z=30-\alpha\). Define
\[
 A=\begin{pmatrix}29&20&-20\\-20&30&20\\20&-20&30\end{pmatrix},
 \qquad
 \mu=(400+z^2,400+20z,400-20z),\quad
 p=(400+z^2,400-20z,400+20z).
\]
The determinant \(\det(xI-A)=f(x)\), and the cross product of the last two rows of \(A-\alpha I\) gives \(\mu\); the transpose gives \(p\). Hence \(A\mu=\alpha\mu\) and \(p^\top A=\alpha p^\top\). Positivity and the ordering claims below follow directly from \(0<z<1\): every coordinate of \(\mu,p\) lies between 380 and 420.

**Upper bound.** For rows in order, the low/middle/high gauged endpoints of \(C_{ei}\mu_i\) are \(123,231,312\). Even the largest possible low value \(11\cdot420\) is below \(20\cdot380\), and \(20\cdot420<40\cdot380\). Take each \(s_e\) equal to its middle value. Then \(L=A\mu=\alpha\mu\).

**Lower bound.** For *any* competing positive gauge \(u\), keep the same named low/middle/high indices \(\ell,m,h\) in each row, without assuming its actual order agrees. The weights \(p_i\) satisfy the strict triangle inequalities, in particular \(|p_\ell-p_h|<p_m\). For any \(s\) the row's weighted absolute errors therefore satisfy
\[
 \sum_i p_i|C_{ei}u_i-s|
 \ \ge\
 p_h(C_{eh}u_h-C_{em}u_m)+p_\ell(C_{em}u_m-C_{e\ell}u_\ell).
\]
Indeed use signed lower estimates for the high and low terms and use the remaining middle weight to absorb the coefficient of \(s-C_{em}u_m\). The three right-hand sides sum to \(p^\top Au=\alpha p^\top u\). A physical radius below \(\alpha\) would have every \(L_i<\alpha u_i\), contradicting this positive weighted lower certificate. Thus \(\alpha\) is the exact optimum.

Modulo 7 the translated polynomial in \(t=x-30\) is \(t^3+t^2+3t+1\); at \(0,\ldots,6\) its residues are \(1,6,5,4,2,5,5\). It has no root, hence the integer monic cubic is irreducible. The root interval is certified by opposite endpoint signs and \(3t^2+2t+1200>0\).

The route that gave the missing determinant coefficient for pairs was a lattice of tight *subset* budget cuts. Here the sharp witness is a positive weighted combination that selects a median within each ternary row. The shift from a pair to a triple is already enough to restore the full parent degree. This is the approximation radius, not a claim about fixed-matrix leakage, high-valence decoding, or the Erdős #600 extremal problem.
