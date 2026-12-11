# The level-11 marked 25-lifts have exact second moment \(n+1\)

**Proved using the [level-11 joint-image calculation](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md).** At a good prime other than 5, let \(Z_n\) be the number of Frobenius-stable primitive lines modulo \(5^{2+n}\) reducing to the rational 25-kernel. For every \(n\ge1\), the natural prime averages are exactly
\[
                    \mathbb E Z_n=1,\qquad \mathbb E Z_n^2=n+1 .
\]
Moreover, conditional on two infinite integral lines, the valuation of their slope difference is \(2+M\), where
\[
              \Pr(M=m)=\frac{24}{25}25^{-m},\qquad m=0,1,\ldots .
\]
The law of \(M\) is identical in the scalar and projective five-cycle sectors, even though the probability that two lines exist differs by a factor of 31. These are étale Frobenius counts, not an identification of crystalline lines.

## 1. The second moment counts differences, not independent lifts

With the earlier marked frame, use the polynomial
\[
                 P(y)=25b y^2+(a-d)y-c/25.
\]
A line at the required level is one root \(y\bmod5^n\). The constant \(c/25\) is independent Haar, so \(\Pr(P(y)=0\bmod5^n)=5^{-n}\) for every fixed \(y\), even after fixing \(a,d,b\). For an ordered distinct pair \(y,z\), let \(\ell=n-v_5(y-z)\) with \(1\le\ell\le n\). Conditional on the other coefficients, once \(P(y)=0\), the second root is equivalent to
\[
                     25b(y+z)+(a-d)=0\bmod5^\ell .
\]
For all \(\ell\), its probability is exactly \(1/(4\cdot5^{\ell-1})\): modulo 5 and 25, \(d\) is a uniform unit independent of \(a\) (vary the determinant modulo 25 while fixing its modulo 11 class). The target is a unit because the correction is divisible by 25. The higher digits of \(d\) are uniform independently. There are exactly \(4\cdot5^{\ell-1}\) differences at index \(\ell\), and \(5^n\) choices for \(y\). The uniform constant cancels the latter count, so each index contributes one. The diagonal contributes one more. Finite Chebotarev makes these Haar moments natural prime averages at each finite depth.

The same proof gives the exact conditional second moments \(1,5,20n-15\) in the unit-difference, valuation-one difference, and depth-two difference sectors, respectively. In the last sector an index \(\ell=1\) contributes 4, and every \(\ell\ge2\) contributes 20. No assertion of independence between different lines is made.

## 2. Two infinite lines have a common geometric separation law

An infinite root pair must come from the deep sector with divisibility of \(c/25\) by 25. Divide the polynomial by this 25 and remove its maximal common factor \(5^T\). The remaining primitive polynomial has unit leading coefficient whenever it has two roots: otherwise the linear coefficient is either a unit and Hensel gives one, or the constant coefficient is a unit and there are none. For a unit leading coefficient, the discriminant is uniform because the constant is uniform. A nonzero square has even valuation \(2M\); conditional on being a square the successive even valuations have weights proportional to \(25^{-M}\). Its root gap in \(y\) has valuation \(M\), so the actual slope gap \(25(y_1-y_2)\) has valuation \(2+M\).

In the projective five-cycle sector the leading coefficient after dividing the original 25 is already a unit, whereas in the scalar sector the extra event of at least one common factor of 5 is needed for two roots. The subsequent primitive square test has exactly the same conditional discriminant law. This proves the separation formula independently of the sector. For each fixed threshold the distance event is locally constant away from the zero-discriminant null locus, so the conditional law transfers to primes by the same finite clopen approximations as in the earlier result.

More explicitly, if the total removed power in the original polynomial \(P\) is \(5^q\) (so \(q=2+T\) in the two-root case), then at any \(n>q\), writing \(N=n-q\),
\[
 Z_n=
  \begin{cases}
    5^{q+\lfloor N/2\rfloor},&N\le2M,\\
    2\cdot5^{q+M},&N>2M.
  \end{cases}
\]
This follows by completing the square in the primitive polynomial. A deep finite count can stabilize well above 2: the extra solutions are terminal congruence neighbors, not new infinite lines.

## 3. Exact false-positive decay

Let \(S_i\) be the Haar probability that an unconstrained three-coefficient quadratic has a root modulo \(5^i\), as in the previous recurrence. With \(S_\infty=185/372\), solve that recurrence to obtain
\[
 S_i-S_\infty=
 \begin{cases}
 (155/312)5^{-i}+(19/3224)125^{-i}, &i\ \mathrm{even},\\
 (235/312)5^{-i}+(19/3224)125^{-i}, &i\ \mathrm{odd}.
 \end{cases}
\]
The finite square test differs from the infinite one by \((7/12)5^{-i}\) for even \(i\) and \((11/12)5^{-i}\) for odd \(i\): only a zero residue modulo \(5^i\) can be a false square. Multiplying by \(4/5\) for a unit leading coefficient and inserting the common-factor recursion gives the displayed solution, including \(S_0=1\). For the marked lines at depth \(n\ge2\), the density of primes with at least one finite lift but no infinite lift is exactly \((S_{n-2}-S_\infty)/500\). This separates existence testing from the growth in the second moment of the actual number of congruence lifts.

## 4. Stabilized finite counts retain the mean but have an infinite second moment

On the Haar space \(Z_n\) converges almost surely to an eventually constant **finite-level count** \(Z_{\mathrm{stab}}\), which is distinct from the number of infinite lines. Off the discriminant-zero null set, the one-root count is eventually a fixed derivative multiplicity, and the two-root count is as in §2. If no infinite root exists, compactness implies that finite roots eventually disappear.

In the two-root case, after division by the compulsory \(5^2\), the common depth \(T\) is geometric with tail \(125^{-t}\), independently of the primitive coefficients. Consequently \(T\) is independent of \(M\) conditional on two roots, and the stabilized count is \(2\cdot5^{2+T+M}\). Thus for every integer \(k\ge0\) its conditional tail on this lattice is
\[
        \Pr(Z_{\mathrm{stab}}\ge 2\cdot5^{2+k}\mid\text{two infinite roots})
                 =\frac{31}{25}25^{-k}-\frac6{25}125^{-k}.
\]
This follows from the elementary convolution of the two geometric tails and implies an infinite second moment. In the deep sector, conditional on passing the compulsory divisibility, the mean stabilized count of the divided polynomial is exactly
\[
       \mathbb E(5^T)\left[\frac5{31}
          +2\frac{125}{372}\mathbb E(5^M)\right]
        =\frac{31}{30}\left[\frac5{31}
          +2\frac{125}{372}\frac65\right]=1 .
\]
Restoring the compulsory factor multiplies the count by 25 but occurs with probability \(1/25\). In the middle sector the analogous factors are 5 and \(1/5\), and in the unit sector the count is one. Therefore \(\mathbb E Z_{\mathrm{stab}}=1\). The finite counts converge in \(L^1\) on Haar space but cannot converge in \(L^2\), consistently with their exact second moment \(n+1\). This is not an unjustified interchange of unbounded prime averages with a 5-adic limit.
