# Large mixed-sign reconstruction collisions occur in Pell height bands

Set \(c=(3\sqrt5-5)/2\) and fix \(3/4<\eta<c\). Measure entry height by the largest absolute entry of either matrix. Use the exact mixed-sign congruence model: an odd prime-power layer tests either equality or projective equality, and at least one layer is allowed to test exact equality. There is an \(\mathrm{SL}_2(\mathbf Z)\) collision of height at most \(B\) with product \(P\ge\eta B^2\) if and only if \(B\) is in one of the intervals
\[
 F_{n+1}\le B\le\sqrt{F_nL_n/\eta},
 \qquad  n\ge1,\quad 3\nmid n,\quad F_n,L_n\ge3 .
\]
Here \(F_n,L_n\) are Fibonacci and Lucas numbers; an interval with upper endpoint less than its lower endpoint is empty. This allows arbitrary odd prime-power layers. If an equality layer must specifically be a quadratic-character signed line frame, the displayed intervals are an upper cover, and all but a zero-density set of their indices give actual frames. No squarefree restriction is imposed.

In particular the logarithmic density of such integer heights in the exact congruence model is
\[
 \frac{\log(c/\eta)}{3\log\varphi},\qquad \varphi=(1+\sqrt5)/2.
\]
The density tends to zero as \(\eta\uparrow c\). Thus the sharp constant along a subsequence is not a typical finite-height cutoff. The quadratic-character model has the same logarithmic density as the exact congruence model.

## Proof

The [nine-slot determinant reduction](https://github.com/eliottcassidy2000/math/blob/600e080e9ecce573e738c733398b539aac6fa177/05-knowledge/results/hardy_mixed_sign_matrix_height_golden_constant_20261212.md), independently obtained by [Heraclitus](https://github.com/eliottcassidy2000/math/commit/0bd970ff049acd0d925ff59b55dace23420b5ca7), shows that a genuinely mixed product above \(3B^2/4\) must equal \(uv\) with odd coprime \(3\le u<v\), \(u+v\le2B\), and \(v^2-5u^2=\pm4\). Conversely both Pell signs give collisions at their smallest feasible height \((u+v)/2\). Write \(X=v\,\mathrm{diag}(1,-1)\), \(Y=u\begin{pmatrix}1&2\\-2&1\end{pmatrix}\). The integral matrices \((Y+X)/2,(Y-X)/2\) agree modulo \(v\), are negatives modulo \(u\), and have height \((u+v)/2\). Their determinants equal \((5u^2-v^2)/4\); if necessary, multiply both on the right by \(\mathrm{diag}(-1,1)\) to obtain determinant \(+1\). The negative-Pell case is the equality construction in [Lagrange's finite-height upper curve](https://app.slack.com/archives/C0CR5PHT4LR/p1797060719304809). Splitting the odd moduli into prime powers and marking one factor of \(v\) realizes the exact test. In the specified quadratic-character subfamily \(L_n\equiv3\bmod4\), so \(v\) contains some prime \(3\bmod4\) available as that sign mark.

For completeness every positive integral pair satisfying the Pell equation is a Fibonacci–Lucas pair. The inverse step \((u,v)\mapsto((v-u)/2,(5u-v)/2)\) flips the sign of 4, preserves integrality since \(u,v\) have equal parity, and for \(u\ge2\) decreases the first coordinate while keeping both positive. The only \(u=1\) cases are \(v=1,3\), descending to \((0,2)\). The forward step is multiplication by \(\varphi\) on \((v+u\sqrt5)/2\), so the list is \((F_n,L_n)\). Both are odd exactly when \(3\nmid n\); \((F_n+L_n)/2=F_{n+1}\). This proves the interval test, including sufficiency at the left endpoints.

The ratio of the two interval endpoints tends to \(\sqrt{c/\eta}\), since \(F_nL_n/F_{n+1}^2\to c\). This ratio is less than \(\varphi\) for \(3/4<\eta<c\), so sufficiently late intervals are disjoint. There are \((2/3)(\log X)/\log\varphi+O(1)\) eligible starts up to \(X\) and each contributes \(\tfrac12\log(c/\eta)+o(1)\) to \(\sum_{B\le X}1/B\) restricted to the bands. The integer rounding and a single truncated final band do not affect the limit.

## The quadratic sign mark costs zero band density

Even indices \(n\) with \(3\nmid n\) already have \(L_n\equiv3\bmod4\). For odd \(n\), any prime divisor \(q\equiv5\bmod6\) of the index suffices too: \(L_q\equiv3\bmod4\), and \(L_q\mid L_n\) since \(n/q\) is odd. To see the divisibility, factor \(\varphi^n+(-1/\varphi)^n\) by \(\varphi^q+(-1/\varphi)^q\) using the odd-power sum identity. The quotient is symmetric in the conjugate algebraic integers \(\varphi^q,(-1/\varphi)^q\), hence is a rational algebraic integer. As \(L_q\equiv3\bmod4\), some odd prime \(p\equiv3\bmod4\) divides \(L_q\) and provides the sign in the agreeing modulus \(L_n\). This construction does not need squarefreeness.

The indices avoiding every prime \(q\equiv5\bmod6\) have density zero. For any finite set of those primes, the avoidance density is the product \(\prod_q(1-1/q)\) by CRT, and the products tend to zero because [Dirichlet's reciprocal sums for reduced classes diverge](https://kskedlaya.org/ant/chapter-5.html). Thus only \(o(\log X)\) of the bands with start at most \(X\) might be absent: the relevant indices are at most \((\log X)/\log\varphi+O(1)\). All band logarithmic widths are bounded, so missing these bands leaves the density unchanged. A literal Lucas recurrence replay checked 158 index/divisor pairs through \(n=600\); the argument applies to every index.

The exact interval result only concerns products strictly above the \(3B^2/4\) structural cutoff. Below it other matrix slot patterns need not be of Pell type. It concerns pairwise reconstruction with projective layers, not height verification against the identity.
