# Balanced orientation probes: sharp cost per tap layer and with unequal axis costs

2026-12-10. Extends [Shannon's balanced orientation support theorem](grh_optimal_balanced_orientation_face_support_23_227_20261210.md). The same parity board simultaneously minimizes the number of taps on every Hamming layer. For arbitrary axis weights there is a different selection rule: choose the \(k\) axes most likely to be fixed. A spectral gap between choices gives an explicit stability bound, including for fractional mixtures. These are statements about probe cost, not a GRH bound or an optimum among arbitrary conductor filters.

Let \(f=2t-1\) on the orientation cube, with \(|f|\le1\), \(f(-x)=-f(x)\), and no Walsh levels below odd degree \(k\). A tap has a mask \(S\subset[d]\) of nonidentity coordinates and a sign vector on \(S\). It is missing exactly when the conditional mean \(Z_S=\mathbb E[f\mid x_S]\) is \(-1\). Give any two taps on the same mask the same nonnegative cost; let \(W>0\) be the sum of all tap costs. Selecting a random tap proportional to cost chooses a mask with some law \(\nu\) and then its signs uniformly.

## Exact weighted rule

Set \(\lambda_U=\Pr_{\nu}(U\subseteq S)\) and \(\lambda=\max_{|U|=k}\lambda_U\). Then the minimum remaining cost is
\[
                     W(1-\lambda/2).
\]
In fact \(\lambda_V\le\lambda\) for every \(|V|\ge k\), by containing a \(k\)-subset. Walsh orthogonality at each mask gives
\[
   2\Pr(Z_S=-1)=\Pr(|Z_S|=1)
       \ \le\ \mathbb E Z_S^2
       =\sum_{U}\lambda_U\widehat f(U)^2\le\lambda.
\]
The first equality uses antipodal symmetry. If \(T\) maximizes \(\lambda_T\), the parity \(f=\pm\chi_T\) has mean zero on masks not containing \(T\) and has mean \(\pm1\) equally often on the others. It attains the bound exactly. This includes correlated mask choices, for example charging only taps that refine one of several admissible local subboards.

If every \(k\)-mask has positive probability, the optimizing functions are exactly those maximizing parities. Equality forces unit Fourier mass supported on eigenvalues \(\lambda\). If some degree-\(k\) coefficient is nonzero, expose its mask alone: there the conditional mean is that coefficient times its parity, and the equality \(\Pr(|Z_S|=1)=\mathbb E Z_S^2\) forces magnitude 1. If all degree-\(k\) coefficients vanish, every strictly larger degree has a strict eigenvalue gap: choose a \(k\)-subset of it and subtract the positive probability of that exact mask. Thus a maximizing function must have a degree-\(k\) coefficient.

For product costs, if the identity site on axis \(i\) costs \(c_i\) and each of its two nonidentity alternatives costs \(u_i\), then \(W=\prod_i(c_i+2u_i)\) and \(\rho_i=2u_i/(c_i+2u_i)\) is the fixed probability. The optimal \(k\)-set takes the largest \(\rho_i\), with \(\lambda=\prod_{i\in T}\rho_i\). For example, with \(d=4,k=3\) and \((\rho_1,\rho_2,\rho_3,\rho_4)=(4/5,3/4,2/3,1/2)\), the best board removes \(1/5\) of the charged cost and necessarily uses the first three axes. With equal cost per tap one recovers \((2/3)^k/2\) as the missing fraction.

## Layer profile and a discrete rigidity check

If the cost is concentrated on masks of size \(s\), then \(\lambda=\binom{s}{k}/\binom{d}{k}\) for \(s\ge k\), and \(\lambda=0\) otherwise. Equivalently the sharp number of missing taps on layer \(s\) is
\[
      2^{s-1}\binom{d-k}{s-k}\quad(s\ge k);
\]
the earlier layers are full. The same \(k\)-parity attains all these bounds at once, so no trade between layers is needed. In particular, *any missing tap on layer \(k\)* already forces an exact \(k\)-parity, whereas a nonparity board leaves that entire layer intact. Relative to the uniform minimal total support, this alone costs it at least \(2^{k-1}\) additional taps. For \(d=6,k=3\), the maximum removals on layers 3,4,5,6 are \(4,24,48,32\), which sum to 108; a nonparity board therefore has at least \(625\), rather than the optimum \(621\), taps.

There is also an exact local diagnostic on a \((k+1)\)-mask. Write \(a_i=\widehat f(S\setminus\{i\})\). There is no degree \(k+1\) term because it is even. The map on sign vectors given by \(y_i=\prod_{j\in S\setminus\{i\}}x_j\) is bijective: \(|S|\) is even, \(\prod_i y_i=\prod_i x_i\), and multiplying \(y_i\) by that product recovers \(x_i\). Thus \(Z_S=\sum_i a_i y_i\); boundedness implies \(\sum_i|a_i|\le1\). No tap is missing unless the sum is exactly one. If exactly \(r\) of the coefficients are nonzero and the sum is one, the missing fraction on this mask is exactly \(2^{-r}\) (each active sign must oppose its coefficient). Apart from a parity board, \(r\ge2\) on any mask with a hole.

## Stability when the best set is separated

Suppose a \(k\)-set \(T\) has eigenvalue \(\lambda\) and all other permitted Walsh modes have \(\lambda_U\le\lambda-\Delta\) with \(\Delta>0\). If the remaining cost exceeds the minimum by at most \(W\eta\), then
\[
   1-|\widehat f(T)|^2\le 2\eta/\Delta,\qquad
   \min_{\sigma=\pm1}\|f-\sigma\chi_T\|_2^2\le4\eta/\Delta.
\]
Indeed \(\lambda-2\eta\le \mathbb E Z_S^2\le
\lambda-\Delta(1-|\widehat f(T)|^2)\), and the second bound follows from \(\|f\|_2\le1\). This is control in the uniformly measured orientation cube, independent of the dimension. In the four-axis weighted example above the next permitted eigenvalue is \(3/10\), so \(\Delta=1/10\). With exact equal costs, ties prevent this gap argument, but the layer-\(k\) rigidity statement remains valid.
