# All critical depths for two pure cubes and two perturbed cubes

December 10, 2026. For \(x_1^3+x_2^3+f(w_1)+f(w_2)\), \(f(w)=aw^3+bw\), this extends the [closed central formula](https://github.com/eliottcassidy2000/math/commit/055431667d83ae0dd9c7d7afe03266197109a9b3) to every target. Take \(p\ge5\), \(ab\in\mathbb Z_p^\times\). Let \(A_p(N)\) be the full solution count mod \(p\), \(U,V\) independent Haar on \(\mathbb Z_p\), \(W=U^3+V^3\), and
\[
 J(z)=\mathbb E(-1)^{v_p(W-z)},\qquad L(z)=\mathbb E v_p(W-z).
\]
The random variable \(W\) has no atoms (fixing \(U\) leaves at most three possibilities for \(V\)). Put \(r=\#\{t:t^3=-1\text{ in }\mathbb F_p\}\).

If \(f'\) has no root mod \(p\), the density is simply \(A_p(N)/p^3\). Otherwise take a \(p\)-adic root \(s\) of \(f'\). There are exactly four critical balls, centered in target space at \(0,0,K,-K\), where \(K=2f(s)\) is a unit and these three residues are distinct. For each ball with center \(k\equiv N\bmod p\), subtract \(p^{-3}\) from \(A_p(N)/p^3\), then add its contribution below. If \(N\not\equiv k\bmod p^2\) it contributes zero. Otherwise set \(t=(N-k)/p^2\):
\[
\begin{array}{c|cc}
 & t\in\mathbb Z_p^\times & t=pz\\ \hline
\text{split}&p^{-2}(1-1/p)&p^{-2}(1-1/p)(2+L(z))\\
\text{nonsplit}&p^{-2}(1+1/p)&p^{-2}(1+1/p)(1-J(z))/2 .
\end{array}
\]
Both central balls are split. The outer ones are split exactly if \(\chi_p(-1)=1\). So the outer branches can read the parity of the depth distribution even though the center only reads its mean.

Indeed in a critical ball each pure variable contributes \(p^3U^3\) or \(p^3V^3\). The Morse change of variables in the two perturbed coordinates gives, after division by \(p^2\), a nondegenerate binary quadratic plus \(pW\), with product form \(XY\) in the split case and a unit multiple of an unramified quadratic norm otherwise. The product density at nonzero \(d\) is \((1-1/p)(1+v_p(d))\) by partitioning \(X\) into valuation shells. The norm density is \((1+1/p)\mathbf1_{v_p(d)\ {\rm even}}\), by its unit norm surjectivity and the even valuation of norms. Evaluate these at \(d=t-pW\) and average. Multiplying \(p^{-4}\) input mass by the \(p^2\) output density scaling gives the stated table. The quadratic signs are immediate from the opposite or identical stationary points.

## Explicit recursion for both readouts

Let \(c(z)\) count solutions of \(u^3+v^3=z\bmod p\). For \(p\nmid z\), every such solution is nonsingular and the subsequent valuation is geometric:
\[
 L(z)=\frac{c(z)}{p(p-1)},\qquad J(z)=1-\frac{2c(z)}{p(p+1)}.
\]
On the zero residue the nonzero solutions give \(r(p-1)\) regular phase boxes, and the all-zero box has mass \(p^{-2}\) and rescales \(W\) by \(p^3\). Hence
\[
 \begin{split}
 L(z)&=r/p+p^{-2}\begin{cases}v_p(z),&v_p(z)=1,2;\\3+L(z/p^3),&v_p(z)\ge3,\end{cases}\\
 J(z)&=1-\frac{2r(p-1)}{p(p+1)}
      +p^{-2}\left(-1+\begin{cases}(-1)^{v_p(z)},&v_p(z)=1,2;\\-J(z/p^3),&v_p(z)\ge3.\end{cases}\right).
 \end{split}
\]
At zero solve the two affine fixed-point equations (contraction \(p^{-2}\)). In particular \(L(0)=(rp+3)/(p^2-1)\), recovering the known central increment. At an outer center with \(\chi_p(-1)=-1\), the appearance of the minus sign in the recurrent \(J\)-branch yields alternating shells in depth blocks of three. This alternation is absent from the central density. The formulas include finite depth without any square-root cancellation estimate or infinitely deep approximation.
