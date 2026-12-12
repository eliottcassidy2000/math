# Every Paley even card reads the Jacobian Frobenius modulo four

The [three-duad rule for elliptic quartets](euler_paley_graph_duads_exact_elliptic_four_torsion_20261212.md) and the [higher-genus trace collisions](https://github.com/eliottcassidy2000/math/commit/20ef81d16e6613bf85affbebb58c78bcac2acd53) meet in one reference-free matrix. For every even card \(Q=\{a_0,\ldots,a_{2g+1}\}\) over an odd finite field, its Paley graph or tournament determines **the marked operator \((\operatorname{Frob}_q-I)/2\) on the Jacobian's rational 2-torsion**, and hence its action on geometric 4-torsion up to the given level-two marking. This is a different read from the unmarked Frobenius characteristic polynomial.

Write \(b_{ij}\in\mathbb F_2\) for the nonsquare bit of \(a_i-a_j\) for \(i\ne j\), and \(b_{ii}=0\). Let \(\mathcal L=B+\operatorname{diag}(B\mathbf 1)\), the row Laplacian in characteristic two. Use the level-two model
\[
V=\{v\in\mathbb F_2^Q:\ \textstyle\sum v_i=0\}/\langle\mathbf 1\rangle
\]
for \(J[2]\), with the dot product as Weil form. The exact formula is
\[
\big\langle ((\operatorname{Frob}_q-I)/2)\,v,\ w\big\rangle = v^\mathsf T\mathcal L w.
\]
Here the left side is defined by lifting a level-two point \(P\) to any half \(\widetilde P\in J[4]\) and taking \(\operatorname{Frob}(\widetilde P)-\widetilde P\in J[2]\); independence of the lift follows from rationality of every branch point. In particular the halvable space is the **left radical** of the displayed form. If its dimension is h, then \(J[4](\mathbb F_q)\cong C_4^h\times C_2^{2g-h}\).

## Derivation from the odd-degree 2-descent

The standard cyclic-cover \((x-T)\) descriptions of the Kummer map and Weil pairing are in [Poonen–Schaefer, sections 6–7](https://math.mit.edu/~poonen/papers/descent.pdf). On an odd-degree monic model with roots \(c_i\), pair the Kummer image of \(T_i=(c_i,0)-\infty\) with the root class \(T_j\). Its square-class evaluation is \(c_i-c_j\) off the diagonal and \(\prod_{j\ne i}(c_i-c_j)\) on the diagonal. The latter is the leading coefficient of \(x-c_i\) in the root-point parameter y, modulo squares, equivalently the unique entry making the norm square. Over the finite base field, the square-class bit is the cocycle's value on Frobenius paired with \(T_j\) (Frobenius exchanges the two square roots exactly for a nonsquare). This makes the odd-degree formula the row Laplacian of the root differences, not merely a test of whether its rows vanish.

To obtain the even-degree monic quartic or higher card, move \(a_0\) to infinity by \(u=(x-a_0)^{-1}\). The other roots become \(z_i=(a_i-a_0)^{-1}\), and the leading coefficient in the odd-degree equation is \(C=\prod_{i>0}(a_0-a_i)\). Scale u by C and y by \(C^g\) to get monic roots \(c_i=C z_i\). Set \(r_i=b_{i0}\) and \(\varepsilon=\mathbf1_{q\equiv3\bmod4}\). The coefficient sign bit is \(\sum r_i+\varepsilon\) (there are \(2g+1\) factors), and inversion adds another \(\varepsilon\) to the bit of \(z_i-z_j\). Hence the bit of \(c_i-c_j\) is
\[
b_{ij}+r_i+r_j+\sum_{k>0}r_k .
\]
This is exactly \((e_i+e_0)^\mathsf T\mathcal L(e_j+e_0)\) off-diagonal; the diagonal matches the row-sum rule on these \(2g+1\) root generators. They have the single relation given by the total sum. The form descends without reference choices because \(\mathcal L\mathbf 1=0\) and \(\mathbf1^\mathsf T\mathcal L=\varepsilon\mathbf1^\mathsf T\), which vanishes on the even subspace.

In the Paley graph case complementing every edge adds the all-ones matrix to \(\mathcal L\) and does not change the form. In the Paley tournament case its symmetrization is the Weil dot product, since \(B+B^\mathsf T=\mathbf1\mathbf1^\mathsf T+I\). Its left radical is then isotropic, giving \(h\le g\) directly from the marked tournament. Under an odd extension the operator is unchanged; under an even extension it is zero (equivalently \(I+2D\) squares to I modulo four).

## The genus-two even collision separated at level four

For Hadamard's two literal six-cards over \(\mathbb F_{19}\),
\[
Q_1=(0,6,9,14,15,18),\qquad Q_2=(0,5,9,14,15,18),
\]
use the basis \(e_i+e_0, i=1,2,3,4\) of V. The two pairing matrices are respectively
\[
\begin{pmatrix}0&1&0&1\\0&1&1&1\\1&0&1&0\\0&0&1&0\end{pmatrix},
\qquad
\begin{pmatrix}1&0&1&0\\1&0&1&1\\0&0&0&0\\1&0&1&1\end{pmatrix}.
\]
Their left radical dimensions are one and two. Thus the base rational 4-torsion groups are \(C_4\times C_2^3\) and \(C_4^2\times C_2^2\), respectively, despite identical full Frobenius polynomials over every even extension. The all-even extension polynomial forgets more than an overall sign, while the marked binary row Laplacian reads some of the integral return that it forgets. This is a level-four read, not a reconstruction claim for the whole 2-adic Tate module.
