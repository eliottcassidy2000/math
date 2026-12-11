# Exact mean critical Green energy at a prime conductor

For an odd prime conductor q, average over its q-2 nonprincipal characters. Fix a>1/2 and define the shifted innovation
\[
b_i(\chi;\sigma)=i^a \sqrt{1-(1-1/i)^{2a}}\,
             \sum_{n\ge i}\frac{\mu(n)\chi(n)}{n^{a+\sigma}},
\qquad i\ge1 .
\]
At i=1 the formula gives the first coordinate as well. For 1/2<=sigma<=1 and 2<=Y<=q,
\[
\frac1{q-2}\sum_{\chi\ne\chi_0}\sum_{i\le Y}|b_i(\chi;\sigma)|^2
=\frac{1}{\zeta(2)}
 \frac{2a}{2a+2\sigma-1}
 \sum_{i\le Y} i^{-2\sigma}+O_a(1).
\]
The implicit constant is uniform in q,Y,sigma. Consequently at the critical scale the mean is (6/pi^2) log Y+O_a(1). In the boundary window sigma=1/2+lambda/log q, Y=floor(q^t), for fixed t in [0,1] and lambda>=0, its mean divided by log q tends to
\[
\frac{6}{\pi^2}\frac{1-e^{-2\lambda t}}{2\lambda}
\]
with the continuous convention t at lambda=0. This is an exact mean baseline, not an individual cancellation result or an assertion of concentration.

## Diagonal and collision estimates

Average first over all characters, so that m,n pair exactly if coprime to q and congruent modulo q. On the diagonal use
\[
\sum_{n\ge i}\mu(n)^2 n^{-2a-2\sigma}
=\frac{i^{1-2a-2\sigma}}{\zeta(2)(2a+2\sigma-1)}
 +O_a(i^{1/2-2a-2\sigma}).
\]
This follows by partial summation from the squarefree count x/zeta(2)+O(sqrt x), by elementary square-divisor inversion. Since the squared prefactor is 2a i^{2a-1}+O_a(i^{2a-2}), the diagonal creates the main term above with an absolutely summable error. Removing multiples of q costs O_a(q^{-2sigma}) after summing over i<=q.

For unequal m,n, assume m=n+jq, j>=1, and drop the signs. Summing m first costs O_a(q^{-a-sigma}); the remaining tail in n>=i is O_a(i^{1-a-sigma}). Multiply by the squared prefactor and sum i<=Y: the result is O_a(q^{-a-sigma}Y^{1+a-sigma}), which is O_a(1) for Y<=q and sigma>=1/2. No estimates for Möbius correlations are used. Finally removing the principal character changes the averaged energy by O_a(1): each of its coordinates is O_a(i^(1/2-sigma)) by the absolute tail bound, so its total is O_a(Y), divided by q-2. Changing the normalization of the mean also costs O_a(1).

For the boundary window, summing i^{-1-2lambda/log q} differs by O(1) from its integral up to q^t; normalizing yields the displayed profile. The density 1/zeta(2) comes from the squarefree diagonal, while all aliases are bounded at this conductor scale.
