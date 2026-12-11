# Borsuk rank-two support can be repaired to an actual contact simplex at linear cost

December 11, 2026. [Gauss's slack-edge stability](https://app.slack.com/archives/C0CR5PHT4LR/p1796954029055769) reduces near rank two to a triple or disjoint pair. At squared radius \(r\in[0.38995,0.3901]\), the actual contact simplex is \(O(\epsilon)\)-close, up to an orthogonal transformation, to a contact simplex **at the same radius** of rank at most two supported on one of those forms. Here \(\epsilon\) is the sum of the bottom two defect eigenvalues. The repair keeps unit diameter constraints on all ten contacts. This is a reduction for the next chord test, not itself a chord exclusion.

## A forest selection inequality at every rank

Use the [edge factorization](gauss_borsuk_rank_one_contact_laplacian_20261211.md) with \(U=1/2-r,\ \tau=2-5r,\ m=U-\tau\), \(z_i=\sqrt{\lambda_i}\) and \(L=\sum_{i<j}c_{ij}g_{ij}g_{ij}^{\mathsf T}\), \(g_{ij}=\sqrt{\lambda_j}e_i-\sqrt{\lambda_i}e_j\). For edge columns \(a_{ij}=\sqrt{c_{ij}}g_{ij}\), sample an independent \(q\)-edge set with probability proportional to squared volume. The [volume-sampling identity](https://www.theoryofcomputing.org/articles/v002a012/) gives expected column projection error
\[
  \mathbb E \sum_{ij}\|(\mathrm{Id}-\Pi)a_{ij}\|^2
     =(q+1)e_{q+1}(L)/e_q(L)
     \le(q+1)\sum_{j>q}\mu_j.
\]
The identity also follows by multiplying each squared residual by the sampled Gram determinant: the product is the Gram determinant with that column adjoined, counted \(q+1\) times. For the inequality, every term of \(e_{q+1}\) has at least one factor from the tail, and summing over all such possible factors only overcounts. Rank below \(q\) is already an exact support case.

The sampled edges form a forest. The span in each of its vertex components \(C\) is the orthogonal complement of \(z_C\) in those coordinates. Write \(\Lambda_C=\sum_{i\in C}\lambda_i\). For an edge \(ij\) crossing components \(C,D\) its residual squared, as a fraction of its trace mass, is exactly
\[
       {\lambda_i\lambda_j\over\lambda_i+\lambda_j}
                         \left({1\over\Lambda_C}+{1\over\Lambda_D}\right)
       \ \ge\ 2\min_i\lambda_i .
\]
This also covers isolated vertices. Therefore some forest has outside edge mass at most \((q+1)/(2\min_i\lambda_i)\) times the eigenvalue tail. Gauss's weight bounds on the stated radius interval give \(\lambda_i\ge.15\), so for \(q=2\) this is at most \(10\epsilon\).

## Repairing the contact weights and edges at the same radius

Each outside edge coefficient is \(O(\epsilon)\) by the lower weight bound, whence its contribution to the equations \(2U-\lambda_i=2\sum_{j\ne i}c_{ij}\lambda_j\) is \(O(\epsilon)\). Isolated vertices' weights are therefore \(2U+O(\epsilon)\), and at most \(2U\) before repair. It suffices to give the repair for small \(\epsilon\); for larger tails the distance estimate follows by a fixed actual rank-two comparison on the compact radius interval.

* **Two disjoint pairs.** Set the isolated weight to \(2U\). Average the two weights within each pair and lower each of the four weights by the same amount to restore total one. Subtracting the two equations in a pair gives \((1-2c_{ij})(\lambda_i-\lambda_j)=O(\epsilon)\). Here \(c_{ij}\le\tau/(\lambda_i+\lambda_j)\le 0.17\), so the averaging changes weights by \(O(\epsilon)\). The common repaired pair weight \(\lambda'\) remains positive and at most \(2U\). Set its edge coefficient exactly to \((2U-\lambda')/(2\lambda')\); that is \(O(\epsilon)\)-close to the original.

* **Triple.** Set the two isolated weights to \(2U\) and lower the three active weights equally to restore their required sum \(1-4U\). For the active weights define \(\delta_i=U\lambda_i-\lambda_i^2/2\). The three exact internal masses \(b_{ij}=c_{ij}\lambda_i\lambda_j\) must be \(b_{ij}=(\delta_i+\delta_j-\delta_\ell)/2\), where \(\ell\) is the third index. Each expression is nonnegative up to \(O(\epsilon)\) after the weight change, by the original equations. Now move the three weights a fraction \(\theta=O(\epsilon)\) towards their common mean \(\bar\lambda=(1-4U)/3\). From the quadratic expression for \(\delta\), every triangle slack after this move is at least
\[
    (1-\theta)(\delta_i+\delta_j-\delta_\ell)
       +\theta\left(U\bar\lambda-\bar\lambda^2/2
                             -(\lambda_\ell-\bar\lambda)^2/2\right).
\]
The bracket is uniformly positive (the mean is between .186 and .188, \(U\ge.1099\), and the adjusted weights lie in \([.149,.23]\) for small \(\epsilon\)). Choose \(\theta\) to fix all three slacks and use the resulting \(b_{ij}\) to define the repaired \(c_{ij}\). All changes are \(O(\epsilon)\).

The repaired positive weights and nonnegative \(c\)'s now satisfy the contact equations exactly. Rebuild \(L'\) from them and set \(B'=U(I-z'z'^{\mathsf T})-L'\). Its trace defect is still \(\tau\) by the diagonal contact equations. Hence \(B'\) is positive on \(z'^\perp\), bounded below there by \(m>0\), and its rescaling by inverse square-root weights gives a valid contact Gram matrix with diagonal \(r\) and pairwise squared distances \(1-2c'_{ij}\le1\). The positive weight relation shows that its circumradius is exactly \(\sqrt r\). All original Gram entries change by \(O(\epsilon)\). Any four columns have a uniformly well-conditioned Gram matrix by the weight bounds and \(m>0\); aligning through a four-column Cholesky frame gives \(O(\epsilon)\) changes of the actual points after rotation or reflection.

## Exact projection norms for the chord calculation

For any exact support, let \(Q\) be the projector in geometric space onto the defect range. For contacts in one connected component \(C\),
\[
 \|Qp_i\|^2=\tfrac12-U/\Lambda_C,\qquad
 (Qp_i)\cdot(Qp_j)=c_{ij}-U/\Lambda_C\quad(i\ne j).
\]
Different components have orthogonal defect-range projections; isolated ones have projection zero. In the lifted coordinates the projector on the range of \(L\) is blockwise \(I_C-z_C z_C^{\mathsf T}/\Lambda_C\). It commutes with \(B=U(I-zz^{\mathsf T})-L\), giving the displayed entries after rescaling by the contact weights; equivalently the active projections are obtained by subtracting each component's weighted centroid. Also the exact leverage numerator at a contact is
\[
           p_i^{\mathsf T}Np_i=
                        \big(U L_{ii}-(L^2)_{ii}\big)/\lambda_i .
\]
Thus a triple component has just two independent weights and every active contact has the same squared range projection \(1/2-U/(1-4U)\), not a freely chosen projection. Two disjoint edges have only one independent pair weight, with orthogonal defect axes. These are exact parameter reductions, including the rank-one boundaries.