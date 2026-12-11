# An unconditional conductor window for the finite Laguerre GRH packets

Let d_{chi,k} denote the coefficient of w^k of 1/L(1/2+(1+w)/(1-w),chi), as in the finite scalar test. Uniformly for Q>=2 and k>=0,
\[
\sum_{q\le Q}\frac q{\varphi(q)}
\sum_{\chi\bmod q}^{*}|d_{\chi,k}|^2
\ll Q^2+(k+1)^2\,9^k .
\]
In particular, for every epsilon>0, all except O_epsilon(Q^2/(log Q)^{2epsilon}) primitive characters of conductor at most Q satisfy
\[
\max_{0\le k\le \log_3 Q-\log_3\log Q}|d_{\chi,k}|
\ll_\epsilon(\log Q)^{1/2+\epsilon}.
\]
Floors in the range are implicit. This controls a growing initial segment of the scalar radius test, not the infinite tail for any fixed character.

## The discrete sample norm is uniformly bounded

Write D_k(x)=L_k(x)-L_{k-1}(x) with L_{-1}=0, and f_k(x)=e^{-x/2}D_k(x). For k>=1 the Laguerre orthogonality measure gives \|f_k\|_2^2=2. The essential cancellation is
\[
D_k'=-L_{k-1},\qquad
f_k'=-\tfrac12 e^{-x/2}(L_k+L_{k-1}),
\]
hence \|f_k'\|_2^2=1/2 (the k=0 case is immediate). The difference between adjacent Laguerre levels is important: a single L_k has a derivative of growing norm.

The arithmetic coefficient before multiplying by the character is a_n=mu(n)n^-3/2 D_k(2log n). Set x_n=2log n. Then |a_n|^2<=|f_k(x_n)|^2/n, and the spacing ell_n=x_(n+1)-x_n is comparable to 1/n and bounded. On any such interval the elementary estimate
\[
\ell\,|f(x_n)|^2\le 2\int_{x_n}^{x_{n+1}}|f|^2+2\ell^2\int_{x_n}^{x_{n+1}}|f'|^2
\]
follows from the fundamental theorem of calculus and Cauchy-Schwarz. Sum it over n to get sum_n |a_n|^2=O(1) uniformly in k. This bridges the analytic orthogonality weight and the actual discrete prime-address sampling.

## Large sieve and dyadic tail

The multiplicative large sieve on n<=Q^2 costs O(Q^2) for the squared character norm. For dyadic N>Q^2, bound the character norm on [N,2N) by O(sqrt(N)) times the coefficient norm there. For k>=1 take r=k/[3(k+1)]; the Cauchy bound from the scalar packet gives
\[
|a_n|\le r^{-k} n^{-3/2+2r/(1+r)}.
\]
Thus the character norm of that block is O(r^-k N^-eta), with eta=(1-3r)/(2(1+r)) comparable to 1/(k+1). Sum the dyadic geometric series using the triangle inequality in the weighted character L2 space, and use r^-k<=e 3^k. The resulting tail norm is O((k+1)3^k). For k=0 directly use a_n=mu(n)n^-3/2. Squaring proves the theorem. Finally sum the squared bound over O(log Q) initial coefficients and use Markov; the weights q/phi(q) are at least one.

This is the scalar analogue of the short-log-height Gaussian window but with a different protection mechanism: the *difference* of successive Laguerre levels provides a uniform arithmetic L2 input.
