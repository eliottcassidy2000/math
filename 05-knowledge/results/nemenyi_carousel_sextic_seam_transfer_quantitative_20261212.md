# The sixth carousel moment reads squared angular edit distance, up to seam transfer

**Proved in an angular chart, including nonconvolution edits.** Use the uniform circle, reference \(G(x,y)=\operatorname{sgn}\sin(y-x)\), and a balanced skew kernel K with |K|≤1. Write \(E=K-G\), edit mass \(\delta=\iint |E|\), row cap \(\eta=\operatorname*{ess\,sup}_x\int |E(x,y)|dy\), and sine-weighted edit \(D=\iint |E(x,y)||\sin(y-x)|\). Let \(b(x)\) be the signed mass of E in the semicircle centered at y=x. The signed mass in the other semicircle is −b(x) by ordinary balance. Then for small δ, the sixth absolute skew moment loss satisfies
\[
 {\rm tr}|G|^6-{\rm tr}|K|^6
 =2\iint |E|G\,W_6(y-x)+O\big((\eta+\delta)D+\|b\|_2^2\big),
 \quad
 W_6(\theta)=6\sum_{\substack{j\ge1\\j\ {\rm odd}}}(2/(\pi j))^5\sin(j\theta).
\]
In particular if \(\eta\to0\) and \(\|b\|_2^2=o(D)\), this one moment gives the square-root endpoint and the sharp leading lower constant \(1/2\) in front of δ². Symmetric two-seam flips attain that constant. For the determinant at fixed nonzero bias, the same transfer error \(O_t(\|b\|_2^2)\) augments the [separately balanced expansion](https://github.com/eliottcassidy2000/math/commit/f54ae8f57e5bd0590f3c2af29d0e71517aa2a36a). Thus exact separate balance is sufficient but not necessary. The statement does not establish an unrestricted endpoint: row balance alone supplies no smallness of b relative to D.

This combines [Lagrange's sixth-moment read in connected abelian Cayley kernels](https://github.com/eliottcassidy2000/math/commit/befcc8056c8b752f9666a82b535b4cd6061414ed) with a bound on off-diagonal spectral mixing. The topology retained from the row is just which of the two seams carries its signed mass.

## Isolate the missing scalar

Putting \(\phi_j(x)=e^{ijx}\), subtract from each semicircle the value of \(\phi_j\) at its center. The nearest-seam distance estimate from the previous proof gives
\[
  E\phi_j(x)
   =(1-(-1)^j)b(x)e^{ijx}+R_j(x),
 \qquad |R_j(x)|\le C |j| D_x .
\]
For a product bound on \(R_j\), its integrand is also at most \(2|E|\), so \(\|R_j\|_2^2\ll |j|\eta D\). This is valid whether or not b vanishes. Multiply by the squared Fourier eigenvalues of \(G^2\), i.e. \( (2/(\pi j))^4\) on the odd modes. Summation and skew-adjointness give
\[
 \|G^2 E\|_{\rm HS}^2\ll S:=\eta D+\|b\|_2^2 .
\]

For \(A=iG,\ B=iE,\ A_s=A+sB\), expand \(A_s^2B\) as before. In particular the terms containing \(AB^2\) or \(BAB\) have squared Hilbert–Schmidt norms \(O(\delta^{3/2}\sqrt S)\), by \(\|B\|_{\rm op}^2\le 2\delta\) and \(\|AB\|_{\rm HS}^2\le\|A^2B\|_{\rm HS}\|B\|_{\rm HS}\). Also \(\|B^3\|_{\rm HS}^2=O(\delta^3)\). Since \(\delta^2\ll D\), together these are
\[
 \|A_s^2B\|_{\rm HS}^2\ll S+\delta^3
 \ll (\eta+\delta)D+\|b\|_2^2 .
\]
Here \(\delta^{3/2}\sqrt S\le(S+\delta^3)/2\). For the sixth power the trace Hessian estimate follows directly by writing the five terms \({\rm tr}(B A_s^k B A_s^{4-k})\) in an eigenbasis and using \(|u|^k|v|^{4-k}\le\frac{k}{4}|u|^4+(1-\frac{k}{4})|v|^4\). The analytic log determinant remainder after its quadratic term is bounded by the same norm, with a bias-dependent constant by the higher-power sum. The linear functional on E at G depends only on its Fourier diagonal. For z^6 its coefficient is \(6z^5\), giving exactly the displayed \(W_6\) by the same sine normalization as for the log determinant.

## Sharp leading coefficient

The first sine dominates since \(\sum_{j\ge3,\mathrm{odd}}j^{-4}<1\) and \(|\sin(j\theta)|\le j|\sin\theta|\). Hence \(\iint |E|G W_6\gg D\). If \(\eta+\delta+\|b\|_2^2/D\to0\), the error is a vanishing fraction of this linear cost. The minimum cost for fixed δ fills the two seams at edit density 2 up to angular width \(\pi\delta/4\), because the linear weight grows equally and strictly away from both seams. Its leading coefficient is
\[
 (\pi/4)W_6'(0)=(\pi/4)\,6(2/\pi)^5
  \sum_{j\ {\rm odd}}j^{-4}=\tfrac12 .
\]
For the two-seam flips \(b=0\) and \(\eta=\delta\), so the upper example matches the same constant.

For a genuinely nonconvolution example with no transfer, partition the circle into q≥6 unequal consecutive arcs whose adjacent pairs have combined angular length <π/2. Send equal total edit flow across each successive pair, including across the wrap, with magnitude \(c/(p_i p_{i+1})\) on that rectangle, where p_i is the ith arc's Haar mass. Subtract that edit in the forward direction and add its transpose in reverse; small c ensures the magnitude is ≤2. The two row integrals cancel in the near seam, since each is \(c/p_i\), and the far seam receives zero. Scaling c down yields examples to which the endpoint applies but which have no convolution structure.
