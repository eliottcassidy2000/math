# Four cubes: the exact local record and the cube-free drop

December 10, 2026. For the four-cube singular series \(S_4(N)\), let \(M_p\) be the local maximum on \(\mathbb Z_p\) and \(M_p^{\rm cf}\) the maximum among targets not divisible by \(p^3\). Then
\[
\begin{array}{c|c|c}
p&M_p&M_p^{\rm cf}\\ \hline
p\equiv1\bmod3&1+7/p+1/p^2&1+6/p-6/p^2-1/p^3\\
p\equiv2\bmod3&1+1/p+1/p^2&1\\
p=3&3&2
\end{array}
\]
(The second row includes 2.) In particular there are positive exact Euler constants \(C_4,C_3\) such that
\[
\max_{1\le N\le X}S_4(N)\sim C_4(\log\log X)^4,\qquad
\max_{\substack{1\le N\le X\\N\ {\rm cube\!-\!free}}}S_4(N)\sim C_3(\log\log X)^3.
\]
For either row-bank \(L_p=M_p\) or \(M_p^{\rm cf}\), and corresponding \(k=4,3\), the constant is
\[
 C_k=e^{k\gamma}L(1,\chi_{-3})^3
       \prod_p (1-1/p)^k(1-\chi_{-3}(p)/p)^3 L_p.
\]
The remaining product is absolutely convergent. This is the cube member of the [solid-number record comparison](pollock_four_solid_records_exact_elliptic_trace_20261210.md), but the deeper bonus is not a Morse lift: the all-zero ball rescales the original cubic.

## The first level and the recursive level

At \(p\ge5\), pair into two sums \(u,w\) and two differences. For \(uw\ne0\) the count at zero is \(p-\chi(-uw)+p\chi(-uw)\mathbf1_{u^3+w^3=0}\). Its last term counts \(1\) or \(3\) slope lines, each of character weight 1 since \((-w/u)^3=1\). Including the axes (each gives \(p(p-1)(1+\chi(-3))\)) and the origin gives the normalized prime-level zero count
\[
 b_p=1+6\mathbf1_{p\equiv1(3)}(p^{-1}-p^{-2}).
\]
For \(p=2\) the cube is a permutation mod 2 and \(b_2=1\). At \(p\ne3\), only the all-zero residue is singular, so on \(p\mid N\) the nonsingular density is \(b_p-p^{-3}\); when \(p^3\mid N\), add \(p^{-1}s_p(N/p^3)\). The factor is volume \(p^{-4}\) divided by the output scale \(p^{-3}\). Off \(p\mid N\) the p-adic density equals its prime-level count. The latter is maximized at the center, since cubing is odd and its fourth Fourier power is nonnegative. When \(p\equiv1\bmod3\), there is a strict prime-level gap at any nonzero residue: cubing is not a permutation, so its fiber-count polynomial does not vanish at a primitive \(p\)th root, and prime characters there have phase distinct from 1. The gap is at least \(p^{-3}\) by integrality, enough to prove the cube-free maximum. At nonsplit primes cubing permutes \(\mathbb F_p\), so off the zero residue the density is exactly 1.

At \(p=3\), the unit input branches are Haar on \(\pm1+9\mathbb Z_3\) (write \(x=\pm1+3t\) and divide \(x^3\mp1\) by 9). Each of the three first-digit input classes has mass \(1/3\). At target \(N\equiv0\bmod9\) the balanced unit-sign words are 19 in number, including the all-zero word, giving nonsingular contribution \(9(19-1)/81=2\). The all-zero branch rescales by 27 and contributes \(s_3(N/27)/3\) when possible. Other residues are bounded by \(16/9\): among the 81 sign words the next largest coefficient of \((z^{-1}+1+z)^4\) is 16. This proves the remaining maxima. At all primes the unrestricted maximum occurs at zero by the fourth Fourier power (or recurrence).

Away from the central line \(N\equiv0\bmod p\), the paired affine curve \(u^3+w^3=4N\) is smooth with geometrically irreducible double cover given by the character weight \(-uw\): a coordinate vanishes simply at a nonzero intercept. The one-zero axes give a quartic character with a simple zero. The usual curve estimates therefore give \(s_p(N)=1+O(p^{-3/2})\) on that branch. Combined with the recursion, uniformly for positive \(N\) and \(p\ge5\),
\[
 s_p(N)=1+\frac6p\,\mathbf1_{p\equiv1(3),\,p\mid N}
            +\frac1p\,\mathbf1_{p^3\mid N}
            +O(p^{-3/2}).
\]
Thus the two rewards have different local costs: one required valuation digit on split primes, three on any prime.

## Global extremes

The product of the chosen maxima through \(y\) is \((C_k+o(1))(\log y)^k\) by the fixed mod-3 Mertens law and absolute convergence of the corrected factors. Choose \(y=\log X\) for the upper bound. Beyond it the negative/oscillating errors have vanishing sum; the total bonus is \(O(\log X/(y\log y))\), since every bonus requires \(p\mid N\).

For unrestricted targets, approximate the maxima at fixed small primes and require \(p^3\mid N\) for other primes through \(y=c\log X\) with fixed small \(c>0\). At those primes the achieved factor differs from \(M_p\) by \(O(p^{-2})\), since the floor \(b_p-p^{-3}\) and the first recursive lift already determine the first-order term. The modulus has size \(X^{3c+o(1)}\). The remaining primes cannot decrease the product by more than \(o(1)\).

For cube-free targets choose exact maximizing residues through the same \(y\), none divisible by \(p^3\), as classes mod \(p^3\) (at 3 use \(9\bmod27\)). The resulting modulus \(q\) is \(X^{3c+o(1)}\). Removing \(N\) with \(p^3\mid N\) for \(p>y\) costs at most \(O(X/(q y^2)+X^{1/3})\) by CRT and summing over \(p\le X^{1/3}\); at small fixed \(c\) this is \(o(X/q)\). Both constructions therefore attain the asymptotic upper bound. The same unrestricted finite-moment/primorial argument proves \(\log\log(1/\Pr(S_{4,\infty}>u))\sim(u/C_4)^{1/4}\); in the moment tail use the independent probabilities \(1/p\) and \(1/p^3\), or upper bound both by \(1/p\). These facts do not settle the all-target four-cubes problem.
