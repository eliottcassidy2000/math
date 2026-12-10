# Binomial ratio-three collisions govern the global amplitude alphabet

December 10, 2026. The [global alphabet law](collatz_global_alphabet_general_budget_weighted_quantization_law_20261210.md) reduces first-order likelihood preservation to counting the distinct nonzero signed amplitudes \(c_{u,r}/\binom br\). The count has an exact arithmetic formula in terms of **ratio-three collisions between binomial coefficients**. Adjacent collisions give an arithmetic progression, distance two gives a Pell orbit, and distance three is exactly a tetrahedral-number equation. This is a theorem about the symbolic one-swap channel, not deterministic Collatz descent or Pollock's covering conjecture.

For \(b\ge6\), set \(m=\lfloor b/2\rfloor\) and
\[
 N_b=\#\{(i,j):1\le i<j\le m,\quad \tbinom bj=3\tbinom bi\}.
\]
Then the number of leading global symbols per surviving candidate needed to keep all leading information is
\[
 \boxed{\kappa_b=4\lfloor b/2\rfloor+5-2N_b.}
\]
The small values at \(b=2,3,4,5\) are \(2,6,11,12\). In particular \(\kappa_b=2b+O(\sqrt b)\), despite the [large-budget near-lossless two-symbol law](https://app.slack.com/archives/C0CR5PHT4LR/p1796885274891309): retaining exactly all of the leading energy and retaining almost all of it are very different requirements.

## Coefficient sets without enumerating words

In the [swap commutator](https://github.com/eliottcassidy2000/math/commit/53593372fcedc30006760ce070d6af63479a7917) write \(\delta=w-z\), \(A_z=A/(1+zA)\), \(B_z=B/(1+zB)\), \(B_w=B/(1+wB)\), where \(z,w\) count the two colors. Expanding the commutator and commuting only factors in the same letter gives
\[
 P-1=\delta^2[(1+zA)B_zA_z-AB_w](1+wA)^{-1}
      -\delta^3(1+zA)B_zA_zB_w(1+wA)^{-1}.
\]
The two-\(B\)-run words have coefficient
\[
 (-1)^{b-\epsilon}z^{\epsilon+i+j-2}w^{k+\ell-1}\delta^3
 \quad\text{on }A^\epsilon B^iA^jB^kA^\ell,
 \qquad \epsilon\in\{0,1\},\ i,j,k\ge1,\ \ell\ge0.
\]
The base red exponent ranges from \(\epsilon\) to \(b-3\). Therefore freely varying \(\epsilon\) gives both signs of \(1\) and \(3\) in every interior column \(2\le r\le b-2\); column 1 has the cubic sign \(3(-1)^{b+1}\), and column \(b-1\) has both cubic signs.

For the remaining one-run words the coefficients, with \(i,j\ge1\) where used, are
\[
\begin{array}{c|l}
 B^iA^j &(-1)^b\delta z^{i-1}(w^j-z^j)\\
 AB^{b-1}&(-1)^{b-1}\delta^2 w^{b-2}\\
 AB^iA^j &(-1)^{b-1}\{\delta z^i(w^j-z^j)+\delta^2w^{b-2}\}.
\end{array}
\]
Collecting equal monomials here adds magnitude two only at columns \(1,2,b-1\): at column 1 its sign is \((-1)^b\), at column 2 its sign is \((-1)^{b-1}\) (from \(i=2\)), and at column \(b-1\) both signs occur (from \(j=1\) in the first and last word types). For \(i=1\) in the last type the apparent column-two terms cancel. The pure columns contain both \(\pm1\) and nothing else. Consequently after pairing \(r\) and \(b-r\), the amplitude inventory is:

* pure columns: \(\pm1\);
* \(r=1,b-1\): both signs of \(1/b,2/b,3/b\);
* \(r=2,b-2\): both signs of \(1/\binom b2,3/\binom b2\), and just one sign of \(2/\binom b2\);
* \(3\le r\le m\): both signs of \(1/\binom br,3/\binom br\).

This accounts for \(4m+5\) amplitudes before collision across denominators. For \(b\ge9\), \(\binom b2/b=(b-1)/2>3\) and \(\binom b3/\binom b2=(b-2)/3>3/2\). Thus the exceptional numerators \(2\) do not collide across denominators, and the only cross-denominator equality is \(1/\binom bi=3/\binom bj\). Checking \(b=6,7,8\) gives the same conclusion (the ratio-three collision at seven is from \(7,21\)). Each collision removes exactly two signed amplitudes; two different index pairs cannot give the same collision, by strict increase of the binomial row up to \(m\). The finitely many lower budgets follow by the same raw word expansion.

## The arithmetic of the collision index

For gap one,
\[
 \binom b{i+1}=3\binom bi
 \quad\Longleftrightarrow\quad b=4i+3.
\]
For gap two, put \(X=2(b-i)-1\) and \(Y=2i+3\). Its equation is
\[
 X^2-3Y^2=-2,\qquad X,Y>0\ \text{odd},\quad X\ge Y+4.
\]
All such solutions are \(X+Y\sqrt3=(1+\sqrt3)(2+\sqrt3)^t,\ t\ge2\). Indeed for odd \(Y\ge3\) the inverse multiplication gives \(X'=2X-3Y>0,\ 0<Y'=2Y-X<Y\), preserving the equation and parity, so it descends to \(X=Y=1\). The index condition \(i+2\le\lfloor b/2\rfloor\) excludes \(t=0,1\) and holds thereafter. This gives collisions at \(b=14,55,208,\ldots\), with recurrence \(b_{t+2}=4b_{t+1}-b_t+2\).

For gap three, put \(A=b-i-1\), \(B=i+2\). The exact equation becomes
\[
 A^3-A=3(B^3-B),\qquad A\ge B+3.
\]
Thus it asks whether a tetrahedral number \((A^3-A)/6\) is exactly three times another. Its projective cubic has the flex at \((A,B)=(0,0)\); putting \(Z=A-3B\) first gives \(Z Y^2=24B^3+27B^2 Z+9BZ^2+Z^3\), and the rational Weierstrass model is
\[
 \mathcal Y^2=\mathcal X^3-27\mathcal X+90,\qquad
 \mathcal X=9+\frac{24B}{A-3B},\quad\mathcal Y=\frac{24}{A-3B}.
\]
This is an exact reduction, not a resolution of the integral-point problem. Larger gaps give higher-degree consecutive products.

Finally \(N_b=O(\sqrt b)\) unconditionally. Fix a gap \(d=j-i\): the ratio is strictly decreasing as its starting index moves right, so at most one \(i\) works. With \(j\le m\), the ratio is at least its value in the last \(d\) steps up to \(m\). The logarithm there is at least
\[
 \sum_{t=m-d+1}^m\frac{b+1-2t}{b+1}\ \ge\ \frac{d^2}{b+1}
\]
by \(\log(1+x)\ge x/(1+x)\). At a ratio-three collision, \(d\le\sqrt{(b+1)\log3}\). The remaining irregularity in the exact alphabet is therefore a sparse diagonal comparison of the binomial table, with the first two diagonals already giving two distinct infinite arithmetic families.
