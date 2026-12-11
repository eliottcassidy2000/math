# The Gaussian corner census is asymptotically Q log^2(Q)/pi^2

Let Q=2^h and count ordered primitive Gaussian quotient corners (a,c), i.e. pairs of positive odd coefficients admitting Q=a u+c v with u,v positive. The coprimality of a,c is automatic. As h tends to infinity,
\[
N(Q)=\frac{Q}{\pi^2}(\log Q)^2+O(Q\log Q).
\]
This counts the geometric vocabulary before asking which rails contain a prime. It also gives a limiting dyadic hierarchy: if the certificate is canonical (or the corner satisfies ac>Q, where it is unique), then the limiting fraction with gcd(u,v)=2^j is 2^(-j-1), for j>=0.

## Count the large corners by the opposite coordinates

The corners with ac<=Q are at most sum_{a<=Q} floor(Q/a)=O(Q log Q). For ac>Q the positive witness is unique: two witnesses would differ by (c,-a) after cancelling gcd(a,c)=1, and the witness with u>c alone would cost more than Q.

Write u=gx, v=gy with gcd(x,y)=1. As g divides Q it is a power of two. The AM-GM inequality in the original equation gives g^2 xy < Q/4. Thus Q/g is even, and because a,c are odd both x,y are odd.

For fixed g,x,y with xy<=Q/(4g^2), the total number of positive odd solutions to ax+cy=Q/g is Q/(2gxy)+O(1), uniformly. Indeed pick the one permissible congruence class for a modulo y, impose odd parity (one class modulo 2y), and range a over the interval 0<a<(Q/g)/x. The endpoints and integer rounding cost O(1); c is then automatically odd. Among those solutions the ones with ac<=Q cost O(g+1) uniformly: either ax>=Q/(2g), in which case c<=2gx and c advances by steps 2x, or cy>=Q/(2g), in which case a<=2gy and a advances by steps 2y. This includes the equality boundary at xy=Q/(4g^2). So the large-corner count is
\[
\sum_{\substack{g=2^j\\g\le\sqrt Q/2}}\frac{Q}{2g}
\sum_{\substack{xy\le Q/(4g^2)\\x,y\ {\rm odd},\ (x,y)=1}}\frac1{xy}
+O(Q\log Q).
\]
The error sum follows from the bound O(T log(2T)) on the number of pairs xy<=T and the convergent sum of 1/g over dyadic g.

## Evaluate the weighted hyperbola

The odd harmonic sum is (log T)/2+O(1). Partial summation in one variable, or integrating that harmonic sum, gives
\[
\sum_{\substack{xy\le T\\x,y\ {\rm odd}}}\frac1{xy}
=\frac18(\log T)^2+O(\log(2T)).
\]
Möbius inversion on odd common divisors now gives the coprime coefficient (1/8) times product_{p odd}(1-p^-2)=1/pi^2. The error is O(log(2T)): the sums of (log d)^k/d^2 for k<=2 converge and the truncated tails do not affect that stated error. Substituting T=Q/(4g^2) and using sum_{j>=0}2^-j=2 plus convergence with log g and (log g)^2 yields the main term. For a fixed g, its separate main term is Q(log Q)^2/(2g pi^2), and the exceptional small-product corners have zero limiting proportion. This proves the hierarchy as well.

The two logarithms come from independent multiplicative ranges of x and y, while the ratio 1:1/2:1/4:... comes from their shared dyadic scale. This is an ordered corner count; identifying the two axes divides by two asymptotically (only (1,1) lies on the diagonal).
