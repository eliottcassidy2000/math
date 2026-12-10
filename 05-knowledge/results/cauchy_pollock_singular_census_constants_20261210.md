# Exact census constants and the cusp law for primitive singular Pollock triples

The [primitive singular classification](https://github.com/eliottcassidy2000/math/commit/1b44841e6895de4b7b3c8cb6998915ca600d2515) gave the order of growth of the \(k=s^4\) stratum with one negative and two positive offsets. This note gives the constants, a power-saving remainder, and the contrasting shape distributions. These are primitive unordered triples in the norm–product model. They are not part of [Kaczynski's rigid \(h=0\) census](https://github.com/eliottcassidy2000/math/commit/a478f2ccfe7ce6811a6d1cf1bbc7e2bbca5323e4), and do not settle the five-tetrahedron conjecture.

Let \(M(X)\) count these triples with central height \(m\le X\), and \(N(S)\) count them with offset sum \(s\le S\), counting **triples**, not distinct heights or layers. Put
\[
 b(u)=1+8u-u^2,\quad d(u)=9-u^2,\quad z(u)=d(u)^2+3b(u)^2,\quad
 F(u)=z(u)^3+16b(u)z(u)d(u)^3.
\]
Then
\[
 \boxed{\begin{aligned}
 M(X)&=\frac{3+\sqrt3}{\zeta(2)}
      \left(\int_1^3 F(u)^{-1/6}\,du\right)X^{1/6}
       +O(X^{1/12}\log(2X)),\\
 N(S)&=\frac{3+\sqrt3}{72\zeta(2)}S^{1/6}\log S+B S^{1/6}
       +O(S^{1/12}\log(2S)),
 \end{aligned}}
\]
where \(B\) is the explicit absolutely convergent residue sum below. The leading constants are approximately \(0.2516238746\) and \(0.03995474907\), respectively.

Under height ordering the rational slope \(p/q\) has limiting density proportional to \(F(u)^{-1/6}\,du\) on \((1,3)\). Under layer ordering the slopes concentrate at 3, but \(6\log(h/s^2)/\log S\) has a uniform limit on \([0,1]\). The layer cusp contributes the logarithm, while no height mass is lost at that endpoint.

## 1. Local weights are the same for both orderings

Use coprime \(p,q\) with \(q>0,\ q<p<3q\). Write \(B_0=q^2+8pq-p^2,\ D_0=9q^2-p^2,\ g=\gcd(B_0,D_0)\), and \(P=B_0/g,L=D_0/g\). The classification gives \(g\mid64\) and
\[
 K=27^{[3\mid L]}64^{[P,L\text{ odd}]},\quad
 s=\frac{64 D_0^6}{Kg^6},\quad
 m=\frac{(D_0^2+3B_0^2)^3+16 B_0(D_0^2+3B_0^2)D_0^3}{Kg^6}.
\]
The formula for \(m\) is obtained by substituting \(m/s=A^3+HA,\ A=(3H^2+1)/4,\ H=P/L\). With \(R=384\), both local weights \(g,K\) are constant on each primitive class \(b=(p_0,q_0)\bmod R\), meaning \(\gcd(p_0,q_0,R)=1\). Indeed \(g=\gcd(B_0,D_0,64)\) and testing parity after division only needs mod 128. Testing \(3\mid L\) is \(p\equiv0\bmod3\) among primitive classes.

The exact mod-128 table, on the 12,288 pairs not both even, is
\[
\begin{array}{c|ccccc}
 (g,[P,L\text{ odd}])&(1,1)&(8,1)&(16,0)&(16,1)&(32,0)\\
 \text{count}&8192&2048&1024&512&512 .
\end{array}
\]
A direct way to reproduce it is to loop \(0\le p,q<128\) excluding both even, compute \(g=\gcd(B_0,D_0,64)\), and tally by the parity of \(B_0/g,D_0/g\). Thus the average of \(g\,2^{[P,L\text{ odd}]}\) is 8. Of the eight primitive mod-3 classes, two have \(3\mid L\). By the Chinese remainder theorem,
\[
 E:=\operatorname{avg}_{b}gK^{1/6}=8(6+2\sqrt3)/8=6+2\sqrt3.
\]

## 2. Height census

Write \(u=p/q\). Then \(m=q^{12}F(u)/(Kg^6)\), with \(F\) positive on the closed interval \([1,3]\). The domain for class \(b\) is a fixed bounded region dilated by \(X^{1/12}\). Its area at \(X=1\) is
\[
 \frac{gK^{1/6}}2\int_1^3 F(u)^{-1/6}\,du
\]
by the area form \(q\,dq\,du\). Its boundary has finite length, including after restricting \(u\) to any fixed subinterval. Counting class \(b\) in this domain has error \(O_R(X^{1/12}+1)\) by covering the boundary by grid cells. To enforce coprimality, apply Möbius inversion over integers \(n\) coprime to \(R\), since class \(b\) already guarantees coprimality at primes of \(R\). On the \(n\)-dilated lattice the error sums to \(O_R(X^{1/12}\log(2X))\); extending the area sum to all \(n\) costs \(O_R(X^{1/12})\). The density for each class is \(\lambda/R^2\) with \(\lambda=\prod_{\ell\nmid R}(1-\ell^{-2})\). Summing areas and using the exact local average proves the first formula and the limiting height-ordered shape distribution.

## 3. Layer census and secondary coefficient

Set \(w=3q-p,\ v=3q+p\). Then \(v>2w>0\) and the class \(b\) imposes \(w\equiv a=3q_0-p_0\bmod R\). Given such a \(w\), the admissible \(v\) are in the single progression \(v=6q-w,\ q\equiv q_0\bmod R\), of step \(6R\). This is a coupled condition; treating \(w,v\) as independent mod \(R\) would overcount by 6. Put \(J_b=gK^{1/6}/2\), so the layer cutoff reads \(wv\le Y=J_b S^{1/6}\).

For a positive representative \(a\in\{1,\ldots,R\}\) define
\[
 h_a=\lim_{U\to\infty}\left(\sum_{\substack{0<w\le U\\w\equiv a\ (R)}}\frac1w-\frac{\log U}{R}\right),\qquad
 A_0=\frac1{12R^2},\quad D_a=\frac{h_a}{6R}-\frac{1+\log2}{12R^2}.
\]
The limit has an \(O_R(1/U)\) remainder by comparison of the reciprocal sum with its integral. The raw nonprimitive count in class \(b\) is
\[
 \sum_{\substack{0<w\le\sqrt{Y/2}\\w\equiv a\ (R)}}
 \left(\frac{Y/w-2w}{6R}+O(1)\right)
 =A_0Y\log Y+D_aY+O_R(\sqrt Y).
\]
Möbius inversion scales \(Y\) to \(Y/n^2\) and replaces the \(w\) class by \(a_n\equiv n^{-1}a\bmod R\). Its sum of errors is \(O_R(\sqrt Y\log(2Y))\). The main terms can be extended over all \(n\) with error \(O_R(\sqrt Y\log(2Y))\), by the convergent reciprocal-square and log-weighted reciprocal-square tails. Thus an exact secondary constant is
\[
 B=\sum_{b} J_b\left(\lambda A_0\log J_b+
   \sum_{\substack{n\ge1\\(n,R)=1}}\frac{\mu(n)}{n^2}
       (D_{a_n}-2A_0\log n)\right).
\]
The sum on \(b\) ranges over the primitive classes used above. The leading coefficient is \(\lambda A_0\sum_b J_b/6=E/(144\zeta(2))\). This gives the second formula.

## 4. Distribution down the cusp

For \(u=p/q\in(1,3)\), \(H=h/s^2=P/L\) is uniformly comparable to \(v/w\): \(B_0\asymp q^2\) and \(q=(v+w)/6\). Let \(T=S^{1/6}\). To impose \(H\le T^\theta\) for fixed \(0<\theta<1\), sandwich it between two cutoffs \(v/w\le cT^\theta\) with fixed constants \(c>0\). At raw height \(Y=J_b T\), the additional bound \(v\le cT^\theta w\) changes the \(v\) sum at \(w=\sqrt{Y/(cT^\theta)}\). The smaller \(w\)'s contribute \(O_R(Y)\), and above the break the harmonic range ends at \(\sqrt{Y/2}\). Its logarithmic length is \((\theta/2)\log T+O(1)\). This gives fraction \(\theta\) of the raw logarithmic coefficient. The same holds after each fixed coprime divisor \(n\) is removed; summation passes to the limit by the bound \(O_R(Y n^{-2}\log(2Y))\) for the raw count. This yields the stated uniform limit. It also gives \(H\to\infty\) in probability, hence \(p/q\to3\), under layer ordering.

## Archive transfers and checks

* [March's modular color decorrelation](https://github.com/eliottcassidy2000/math/commit/fc55246ae675f6bc9a57e645b73039b304767b1a) retains a reversible almost-diagonal coordinate map instead of treating the transformed channels independently; here \(v=6q-w\) preserves the class coupling and the Jacobian factor 6.
* [July's primitive-triangle Fourier correction](https://github.com/eliottcassidy2000/math/commit/367a7644bc1ac3011f9877646a19e1575595d098) is a reminder to divide the rational parametrization by its actual gcd before assigning area or local weights.
* [October's Farey address notes](https://github.com/eliottcassidy2000/math/commit/836cb689df8f365bf6e0b9aca036501331c50cba) track a cusp via its approaching rational addresses. Here the two linear factors identify the harmonic coordinate and let the distribution be extracted before averaging. The recent linkage-scheduling and jet discussions independently prompted preserving the separate local weights until the final count, rather than importing a single average prematurely.

Exact tests: the height circuit gives 2,518 triples at \(X=10^{24}\). It suffices to enumerate \(q\le400\) since \(m\ge q^{12}/2^{24}\). The layer circuit gives 1,942 triples at \(S=10^{18}\), of which 844 satisfy \(H^2\le1000\) (the half-log cutoff). It suffices to enumerate \(wv\le128000\), filter \(v>2w\) and \(v+w\equiv0\bmod6\), and recover \(p,q\). These are exact finite checks, not the constants' proof; the displayed numerical integral was evaluated separately.
