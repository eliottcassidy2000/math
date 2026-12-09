# Why these torsion orders? Cusp widths, a repeated-2 cover, and two descents

**PROVED here:** the arithmetic of the marked cusp widths recovers the exact two genus-zero lists without using the torsion classification; adding the second 2-mark changes the cusp branching and separates 10 and 12 from 8; elementary 2-isogeny descents on the classical modular models exclude the two extra rank-two candidates. Separate small-prime reduction gives support constraints, not a universal classification. The full rational exclusion on the cyclic rail remains the classical global theorem.

This continues the [Petersen and actual torsion lifts](mazur_integral_torsion_lifts_and_petersen_richelot_20261209.md), the [common-mark level-11 fiber](schoenfeld_level11_torsion_flags_20261129/README.md), and the [ordered quartic model of \(X_1(14)\), THM-3034](../../01-canon/theorems/THM-3034-ordered-quartic-cross-wall-x1-14-and-diamond-quotient.md). The [dyadic conductor](sqrt2_splitting_recursion_integral_cyclotomic_defect_20261209.md) and [dyadic comparison square](prime_hexagon_integral_square_20261208/README.md) supply the design question: does one extra bit produce two honest sheets or an integral modification? Here that question has an actual modular-curve answer, not a numerical analogy.

## 1. Cusp monodromy gives exactly the cyclic genus-zero list

\(X_1(N)\) marks a point \(P\) of exact order \(N\). Over the complex numbers, for \(N\ge5\) its group is torsion-free in \(\operatorname{PSL}_2(\mathbb Z)\): the possible traces of lifts of nontrivial elliptic elements are \(0,\pm1\), inconsistent with trace \(\pm2\bmod N\). Let \(\mu(N)\) be its projective index and \(c(N)\) its cusp count. Then
\[
 \mu(N)=\tfrac12N^2\prod_{\ell\mid N}(1-\ell^{-2}),\quad
 c(N)=\tfrac12\sum_{d\mid N}\varphi(d)\varphi(N/d),\quad
 g(N)=1+\mu(N)/12-c(N)/2.
\]
The index counts primitive pairs modulo \(N\), modulo sign. The cusps are orbits of the translation \(T:(a,c)\mapsto(a+c,c)\) on those pairs. For \(d=\gcd(c,N)\), there are \(\varphi(N/d)\) choices of \(c\), and \(a\) is determined modulo \(d\) and must be a unit there. Sign acts freely on those orbits for \(N\ge5\): a fixed orbit would require \(2c=0\bmod N\) and \(2a=0\bmod d\), hence \(d\mid2\), which cannot happen for such \(c\). The genus formula is Riemann–Hurwitz with ramification orders 2,3 at the elliptic points of \(X(1)\) and the cusp widths at infinity.

In particular, for a prime \(p\ge5\), \(g(p)=(p-5)(p-7)/24\). This sees why the next prime 11 changes geometry while 5 and 7 are still rational curves. \(X_1(1),\ldots,X_1(4)\) are the small genus-zero levels (for \(N=2,3,4\) the projective group is \(\Gamma_0(N)\), as every unit is a sign). The formula gives genus zero at \(5,6,7,8,9,10,12\), and no others:
* every prime \(\ge11\) has positive genus, and any multiple maps nonconstantly to that lower-level curve;
* for levels supported on \(2,3,5,7\), the minimal numbers outside the proposed list under divisibility are
\[
\begin{array}{c|rrrrrrrrrrr}
N&14&15&16&18&20&21&24&25&27&35&49\\ \hline
g(N)&1&1&2&2&3&5&5&12&13&25&69 .
\end{array}
\]
To get this finite checklist, the first excluded pure powers are \(16,27,25,49\); combining two primes leaves \(14,15,18,20,21,24,35\) as the minimal exclusions, and combining three distinct primes contains an excluded pair. A nonconstant map to positive genus again suffices. This is a genus classification, not an arithmetic assumption about rational points.

This explains a real asymmetry between \(12=4\cdot3\) and \(15=3\cdot5\): both glue smaller allowed marks, but in the single normalized fiber product over the same \(X(1)\), the index/cusp counts are \((48,10)\) and \((96,16)\). The first stays genus zero; the second gains a handle. A second useful distinction is that \(X_0(13)\) has genus zero but \(X_1(13)\) has genus two. Being able to specify the subgroup is strictly cheaper than specifying one rational generator.

For the allowed levels, a rational cusp presents a genus-zero curve as a rational family (one can mark the component generator on the split \(N\)-gon). At fine levels \(N\ge5\) the noncuspidal points give genuine marked elliptic curves; the small levels can be handled by explicit models. For exact torsion groups rather than specified subgroups see [Kubert's families](https://doi.org/10.1112/plms/s3-33.2.193). **The converse is arithmetic:** positive genus does not itself exclude even one rational noncuspidal point. The classical [Mazur–Tate proof for order 13](https://pub.math.leidenuniv.nl/~vonkjb/teaching/2017_math596/MazurTate.pdf) and [Mazur's Eisenstein-ideal proof](https://numdam.org/articles/10.1007/BF02684339/) close that step, not the genus formula. For a field-change check the same genus-two curve \(X_1(13)\) has elliptic realizations over \(\mathbb Q(\sqrt{17})\) (see [Kamienny–Najman, Theorem 3](https://arxiv.org/abs/1103.5906)); the genus has not changed.

## 2. The second 2-mark reads the parity of the very same return

For even \(N\), \(X_1(2,N)\) marks \(P\) of order \(N\) and \(Q\in E[2]\) outside the line generated by \((N/2)P\). It is the modular curve for \(\Gamma_1(N)\cap\Gamma(2)\) and is a degree-two cover of \(X_1(N)\) for \(N\ge4\). At a smooth marked fiber, the two choices of \(Q\) differ by \((N/2)P\). Thus the cover asks whether the extra 2-bit remains on its own sheet under return, not whether \(N\) is even.

For \(N\ge6\) even and a cusp represented by the first column \((a,c)\) of \(g\in\operatorname{SL}_2(\mathbb Z)\), the return is \(gT^w g^{-1}\) with
\[
                 w=N/\gcd(c,N).
\]
Indeed the diagonal and lower-left tests reduce to \(N\mid acw,c^2w\), equivalently \(N\mid cw\), using \(\gcd(a,c)=1\). A lift with both diagonals \(-1\) instead would force \(N\mid4\). Its mod-2 action is conjugate to \(T^w\), which fixes both extra 2-marks if \(w\) is even and swaps them if \(w\) is odd. There is no interior branch for these torsion-free levels. So the exact branch count is
\[
 b(N)=\tfrac12\!\sum_{\substack{d\mid N\\2^{v_2(N)}\mid d}}
                    \varphi(d)\varphi(N/d),
 \qquad
 g(X_1(2,N))=2g(X_1(N))-1+b(N)/2 .
\]
This is a literal instance of the old “same marked return, then read the 2-primary defect” idea. It is a cusp covering calculation, not an identification of modular curves with the earlier finite lattice.

\[
\begin{array}{c|rrrr}
N&6&8&10&12\\ \hline
g(X_1(N))&0&0&0&0\\
b(N)&2&2&4&4\\
g(X_1(2,N))&0&0&1&1
\end{array}
\]
For \(N=2\) the extra-mark curve is \(X(2)\), the Legendre line. At \(N=4\) the base is \(X_0(4)\); the cusp widths at \(\infty,0,1/2\) are \(1,4,1\), so the double cover has two branch cusps and genus zero. For every other even \(N\) the base already has positive genus. This proves that the rank-two genus-zero list is **exactly \(2,4,6,8\)**. In particular cyclic 10 and 12 remain unobstructed at the level of geometry; it is specifically the *second independent 2-mark* that creates four branch points.

An explicit rank-two order-6 witness, complementary to the [Pythagorean order-8 lift](mazur_integral_torsion_lifts_and_petersen_richelot_20261209.md), is \(y^2=x(x+5)(x+32)\). The line \(7x+8\) has triple contact at \((4,36)\) since the cubic minus its square is \((x-4)^3\), so this point has order 3. Full rational 2-torsion then gives \(C_2\times C_6\), and the good point counts at 7 and 11 are both 12, establishing the exact group.

## 3. Two elementary arithmetic closures after the branching test

The classical [models and cusp coordinates, Kamienny–Najman, equations (13)–(16)](https://arxiv.org/pdf/1103.5906#page=4), identify the curves as
\[
 X_1(2,10):E_+,\ y^2=x^3+x^2-x,\qquad
 X_1(2,12):E_-,\ y^2=x^3-x^2+x.
\]
Their origins at infinity are cusps; for \(E_+\) the rational points with \(x=0,\pm1\) are cusps, and for \(E_-\) the rational points with \(x=0,1\) are cusps. We now prove all rational points are in these sets without using the general torsion theorem.

Use the 2-isogeny \(E:y^2=x(x^2+A x+B)\longrightarrow E':y^2=x(x^2-2A x+A^2-4B)\) with kernel \((0,0)\). The descent map is the square class of \(x\), with values 1 at infinity and \(B\) at \((0,0)\); its kernel is the image of the dual isogeny. Briefly, the dual landing \(x\)-coordinate is the square \((y'/2x')^2\), and solving for a preimage when \(x=u^2\ne0\) gives a quadratic discriminant \(16(y/u)^2\); the zero point is handled by the extra roots of the dual cubic. A squarefree representative can use only primes dividing \(B\): if \(v_\ell(x)<0\), the cubic's valuation is \(3v_\ell(x)\), and if \(v_\ell(x)>0\) at \(\ell\nmid B\), it is \(v_\ell(x)\). Both must be even. In these two examples the source has only one rational nonzero 2-point, and \(B'=A^2-4B\) is nonsquare. The two isogeny indices then give \(2^{\operatorname{rank} E}=|\alpha(E)|\,|\alpha(E')|/4\): take \(E/2E\), factor \(2\) through the isogeny and its dual, and divide the intermediate index by 2 for the dual kernel, which is nontrivial in the dual descent image.

* For \(E_+\), \(B=-1\) gives precisely the two square classes \(1,-1\). Its dual has \(B'=5\) and equation \(y^2=x((x-1)^2+4)\), so only the positive classes \(1,5\) occur, both realized. The rank is zero. Good point counts at 3 and 7 are both 6. The six rational points are infinity, \((0,0)\), and \((\pm1,\pm1)\) with independent signs (both values \(x=\pm1\) give right-hand side 1). They are all cusps.
* For \(E_-\), \(B=1\) and real points have \(x\ge0\), so the descent image is trivial. Its dual is \(y^2=x(x^2+2x-3)\), giving the classes \(-3\) at the zero point and \(-1\) at \((-1,2)\), hence all four allowed classes. Rank is again zero. Good point counts at 5 and 7 are both 8. The point \((1,1)\) doubles to \((0,0)\), and there is only one nonzero rational 2-point. The only possible larger group would be cyclic of order 8, but a half of \((1,\pm1)\) would have a rational \(x\)-coordinate solving
\[
                x^4-4x^3+2x^2-4x+1=0
\]
by the doubling formula \((x^2-B)^2/[4x(x^2+Ax+B)]\). The only candidates \(\pm1\) fail. Thus the only rational points are infinity, \((0,0),(1,\pm1)\), all cusps.

Consequently the second mark does not merely increase genus at 10 and 12: these two particular genus-one curves have **no noncuspidal rational lift**. Combined with the cyclic order list, this re-excludes the only two extra possibilities on the rank-two rail, by explicit small descents rather than by invoking that part of Mazur's classification. It does not shortcut the harder cyclic exclusions.

## 4. An independent local pressure, and what remains global

Over \(\mathbb Q\), if \(p\ge3\) is good, the kernel of reduction over \(\mathbb Q_p\) is the formal group on \(p\mathbb Z_p\) and torsion-free (its formal logarithm is injective there for unramified \(\mathbb Q_p\)). Thus **all** rational torsion injects at such a good prime. Hasse gives
\[
                  |E(\mathbb Q)_{\rm tors}|\le \lfloor(\sqrt p+1)^2\rfloor .
\]
So a curve with cyclic order 12 must be bad at 3 and 5; a curve with \(C_2\times C_8\) must be bad at 3,5,7. This explains why large allowed orders need nontrivial local modifications at small places, but cannot finish the classification: \(E_{p^N}/\mathbb Q_p\) already has a local point of order \(N\) represented by \(p\) for **every** \(N\), via Tate uniformization. Local allowance at each prime is not one global integral lift.

The three explanations therefore do different work: cusp widths give the two geometric lists, the repeated-2 sheet calculation plus descent explains the concrete 10/12 asymmetry, and bad-place constraints say what any large marked lift must pay locally. To go beyond those toward an absolute comparison one needs a global arithmetic obstruction to simultaneously realizing a marked lift; neither genus nor the separate local clocks provide it by themselves.
