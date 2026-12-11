# The first irregular-bank penalty is an exact quadratic approximation norm

Fix \(K\ge3\) and integers \(r_0,\ldots,r_K\), with \(r_0=r_1=0\). The offset bank is \(iD+r_i,\ 0\le i\le K\), for integer \(D\to\infty\). Let \(\tau_D=\sqrt D\,\inf t\) where the infimum is over budgets allowing all \(K+1\) marks to be supplied by **distinct** primitive pencils on some unimodular lattice. Define the finite minimax error
\[
 \delta=\min_{q\in\mathbb R[X],\,\deg q\le2}\max_{0\le i\le K}|r_i-q(i)|.
\]
Then
\[
 \delta<\sqrt2-1\quad\Longrightarrow\quad
 \tau_D=1+\delta+O_{K,r}(D^{-1}).
\]
If \(\delta\ge\sqrt2-1\), then \(\liminf\tau_D\ge\sqrt2\). In particular this computes the leading nonzero penalty for the incompatibility detected in the seminar's quadratic-error criterion. The theorem does not give the next branch when an adjacent determinant of magnitude two can enter.

For four consecutive addresses the error is just
\[
 \delta=\frac{|r_3-3r_2+3r_1-r_0|}{8}.
\]
Thus the single off-step bank \(0,D,2D,3D+1\) has least normalized budget \(9/8+O(D^{-1})\). Residuals \(+2,+3\) at the last mark give \(5/4,11/8\) instead; a residual of magnitude at least four cannot be attained below the next threshold \(\sqrt2\) in the limit.

## The integer frame is stable throughout the determinant-one region

In units of \(t_0=D^{-1/2}\), write the marked vector as \((x_i,b_i-(iD+r_i)x_i)\), orienting \(x_i\ge0\). Shortness means \(x_i+|b_i|\le\tau\). If \(\tau\le\tau_0<\sqrt2\), every adjacent determinant in the physical lattice is \(-x_i x_{i+1}+O_{\tau_0,r}(D^{-1})\); it is a nonzero integer between \(-2\) and \(1\) for large \(D\), hence is \(-1\). In particular \(x_i x_{i+1}=1+O(D^{-1})\) and the \(x_i\) are bounded away from zero. Adjacent vectors are bases. In physical coordinates,
\[
 v_{i+1}=k_i v_i-v_{i-1},\quad k_i\in\mathbb Z,\qquad
 k_i=(x_{i+1}+x_{i-1})/x_i=2/x_i^2+O(D^{-1}).
\]
Since \(x_i\le\tau_0\) and \(x_i\ge 1/\tau_0+O(D^{-1})\), each \(k_i\) equals 2 or 3 for large \(D\). Moreover \(k_i k_{i+1}=4+O(D^{-1})\), so neighboring interior values must both be 2. There are at least two interior values by \(K\ge3\). Thus the entire frame is exactly \(v_i=(1-i)v_0+i v_1\), not just approximately linear. From \(x_1x_2-x_0x_1=O(D^{-1})\) and this recurrence one gets \(x_1-x_0=O(D^{-1})\), and hence every \(x_i=1+O_{K,r}(D^{-1})\).

## Vertical data read only the quadratic defect

Write \(u=D(x_0-x_1)\), \(\beta_0=b_0,\ \beta_1=b_1\). Shearing the exact frame back at mark \(i\) gives, with no approximation before using the \(x_i\) bound,
\[
 b_i=(1-i)\beta_0+i\beta_1-i(i-1)u+r_i x_i
     =r_i+\big((1-i)\beta_0+i\beta_1-i(i-1)u\big)+O(D^{-1}).
\]
The expression in parentheses ranges over all quadratic polynomials as the three parameters vary. Thus any successful bank below a fixed \(\tau_0<\sqrt2\) obeys \(\tau\ge1+\delta-O(D^{-1})\).

For the converse, choose the three parameters to achieve the finite minimax error. Impose \(x_1=x_0-u/D\), and solve the positive-root equation
\[
 x_0x_1+(x_1\beta_0-x_0\beta_1)/D=1
\]
for \(x_0=1+O(D^{-1})\). The first two physical vectors are now a determinant-minus-one basis. The integer coordinate vectors \((1-i,i)\) give distinct primitive vectors for all marks. Each has width at most \(1+\delta+O(D^{-1})\) in the normalized units. This proves the upper bound, and below \(\sqrt2\) it can be compared to the lower bound in the same determinant regime. Finally the four-mark functional with coefficients \((-1,3,-3,1)\) kills exactly the quadratic subspace and has \(\ell^1\) norm 8; aligning the signs attains the stated distance. This gives an exact arithmetic penalty rather than merely detecting that a penalty exists.
