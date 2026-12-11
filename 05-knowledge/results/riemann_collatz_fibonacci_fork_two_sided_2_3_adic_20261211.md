# The Collatz fork has a two-sided 2–3-adic address

December 11, 2026. The [fully labeled 16-visible Collatz fork](riemann_collatz_16_visible_all_ties_fibonacci_fork_20261211.md) has a short 43-strip and long 86-strip return. The 3-adic coordinate reads which return is next. There is a complementary **2-adic coordinate that reads which return came last**. The two tests give an exact product count in finite CRT windows, and a two-sided symbolic system without an array of states. This is a result for the recurrent component and the specified common Bellman potential, not a general Collatz descent theorem.

## Exact affine constants and a common coordinate

Put \(A=2^{90}\), \(B=3^{43}\), \(L=A-B\), and \(d=15\). Composing the labeled inverse strips of the [standalone replay](https://github.com/eliottcassidy2000/math/blob/667d4e4a25ddb4942c60730d253acc0350a61fbb/04-computation/experiments/collatz_16_visible_all_tight_scc_20261211.cpp) gives the pullbacks of the short and long returns:
\[
    x=\frac{Bx'+c}{A},\qquad x=\frac{B^2x'+b}{A^2},
\]
where
\[
 c=1675860773189262568668008129,\qquad
 b=5064803067389818908286079719491245657566277740295541179.
\]
For an exact check, start \(a_0=1,B_0=1,c_0=0\), and for successive replay gaps \(e_i\) set \(a_{i+1}=2^{e_i}a_i,\ B_{i+1}=3B_i,\ c_{i+1}=2^{e_i}c_i+B_i\). After each full word this gives the corresponding coefficients above. The retained fork residue is \(11442035\bmod3^{15}\); both pullbacks preserve that cylinder and its two immediate revealed lifts at the fork are different.

Center at the short fixed point by setting
\[
 y=\frac{Lx-c}{3^d},\qquad
 C=\frac{L b-(A^2-B^2)c}{3^d}.
\]
On the fork cylinder \(y\) is integral and lies on one arithmetic progression of step \(L\), and \(C\) is integral with \(v_3(C)=0\). The constants also give **\(v_2(C)=27\)**, so put \(C_0=C/2^{27}\), an odd 3-adic unit. After restricting to the sublattice \(2^{27}\mid y\), put \(z=y/2^{27}\). This sublattice is forward invariant; moreover any integer orbit reaching the fork outside it enters after one return, since the two forward multipliers increase 2-adic valuation by at least 90 unless the long branch's translation already gives valuation at least 27. The \(z\) values now lie in one progression of step \(L\), with \((L,6)=1\). In this coordinate the entire recurrent forward test is
\[
    f_0(z)=Az/B\quad(B\mid z),\qquad
    f_1(z)=(A^2z-C_0)/B^2\quad(A^2z\equiv C_0\bmod B^2).
\]
The endpoint checks are sufficient, not merely necessary, because each full inverse word maps the whole fork cylinder into the corresponding labeled prefix cylinder in the replay. The two forward conditions are disjoint already modulo three.

## The complementary test and exact finite counts

A possible **previous** return is read in the opposite direction:
\[
     f_0^{-1}(z)=Bz/A\quad(A\mid z),\qquad
     f_1^{-1}(z)=(B^2z+C_0)/A^2\quad(B^2z\equiv-C_0\bmod A^2).
\]
These conditions are disjoint already **modulo two**, because \(C_0\) is odd. The progression mod \(L\) is preserved in both directions: \(A\equiv B\bmod L\), \(C_0\equiv0\bmod L\), and the denominators are units modulo \(L\). The last divisibility follows from the formula for \(C\) and \((L,6)=1\). Thus all preceding and succeeding steps in these two tests correspond to literal integer returns when both divisibility and progression conditions are met.

Give the short return weight one and the long return weight two, in units of 43 strips. For any \(u,v\ge0\), the exact number of residue classes modulo \(A^uB^v\) on the \(z\)-progression that support a past of total weight \(u\) and a future of total weight \(v\) is
\[
                           F_{u+1}F_{v+1}.                     \tag{1}
\]
For the past, the forward affine maps on \(\mathbb Z_2\) are contractions with ratios \(A^{-1}, A^{-2}\), and their images are disjoint. Fixing a sequence of weights summing to \(u\) selects one cylinder modulo \(A^u\); distinct reverse words give disjoint cylinders by their first different branch. The inverse maps do the same in \(\mathbb Z_3\), selecting a cylinder modulo \(B^v\) for a future of weight \(v\). There are Fibonacci numbers of each kind by the two possible return lengths. CRT combines every pair because the progression step is a unit in both rings. This is a finite-address count with no independence assumption about the original Collatz iterations.

For example in an arbitrary interval containing at most \(X\) consecutive progression positions, the number of such \(z\) is at most
\[
                  F_{u+1}F_{v+1}\left(1+\frac{X}{A^uB^v}\right),
\]
and in one complete residue block it is exactly (1). The count concerns integer compatibility with the fork return words; for a positive starting \(x\), a past obtained by these pullbacks is positive, and a finite future may be further restricted by requiring that intermediate integers stay positive.

There is a direct two-sided interpretation. Let \(K_2\) be the Cantor set of infinite pasts under \(f_0,f_1\) in \(\mathbb Z_2\), and \(K_3\) the Cantor set of infinite futures under their inverses in \(\mathbb Z_3\). Applying the next branch to both coordinates on \(K_2\times K_3\) adds that branch to the past and removes it from the future. Because both families have disjoint images, this is conjugate to the full two-sided shift on two return letters. The one-coordinate dimensions are \(\log\phi/(90\log 2)\) and \(\log\phi/(43\log3)\), with \(\phi=(1+\sqrt5)/2\). In the max metric the product has their sum, by weighting each branch by its similarity ratio to the respective dimension and using the resulting cylinder measures. These contraction calculations use the usual [self-similarity construction](https://maths-people.anu.edu.au/~john/Assets/Research%20Papers/fractals_self-similarity.pdf). The product is not an identification of an integer with an arbitrary compatible pair of infinite local coordinates.

## A real check bounds every literal integer past

Write \(\rho=A/B\). The two positive pullbacks in the original \(x\)-coordinate have real contractions \(\rho^{-1},\rho^{-2}\), and send \([0,4]\) respectively into \((1.35,1.36)\) and \((3.30,3.31)\). The inclusions follow directly from the displayed integers \(b,c,A,B\); for example \(\rho>3{,}000{,}000\). Thus every nonempty backward word of total weight \(u\) maps a positive \(x\) to \(\rho^{-u}x+\xi\) with \(\xi\) in one of those two intervals, by applying the same word to 0. If \(\rho^{-u}x\le3/5\), the result is strictly between 1 and 2, or strictly between 3 and 4. Therefore **no positive integer at the fork has an integer past of total weight \(u\) once \(\rho^u\ge(5/3)x\)**. This is a finite quantitative exclusion of deep pasts, not of infinite futures.

In the real metric on future code words, a common initial return word of weight \(j\) gives distance comparable to \(\rho^{-j}\); in the 3-adic future metric that distance is comparable to \(B^{-j}\). The same symbolic future therefore has real-shadow dimension \(\log\phi/\log\rho\) and a snowflake comparison exponent \(\log\rho/\log B\). The real separation does not force equality between the two local readings for an aperiodic address. Equation (1) describes the finite simultaneous information that is actually available.
