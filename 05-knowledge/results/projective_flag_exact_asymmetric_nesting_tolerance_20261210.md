# Exact asymmetric nesting tolerances in a three-dimensional code

December 10, 2026. Extend the [sharp ternary point–line flag bound](absolute_artin_ternary_flag_sharp_regret_20261210.md) to arbitrary prime powers \(q\) and separate budgets for the two grades. For a three-dimensional \(q\)-ary code, place weights at projective points of its dual according to the nonzero column functionals; the total code length \(s\) may include zero columns. Write \(a,b\) for the maximum point and line weights. A nested quotient flag corresponds to a point \(P\) on a line \(L\), with overruns \(a-w(P)\) and \(b-w(L)\). For nonnegative integer tolerances \(x,y\), the **shortest length admitting no flag within both tolerances** is exactly
\[
 \boxed{2x+y+3+3\left\lceil\frac{x+y+2}{q-1}\right\rceil.}
\]
Here \(x\) is the point-grade tolerance and \(y\) the line-grade tolerance. The all-prime-power statement is coding geometry; its direct Artin interpretation concerns the ternary square-zero detector. There is no arithmetic descent claim for arbitrary \(q\) in this note.

## Obstruction certificate and sharp configuration

Take a heaviest point \(P_*\) and a heaviest line \(L_*\). Failure implies they are nonincident. Let \(c\) be the maximum point weight on \(L_*\). The best point on \(L_*\) must miss its tolerance, so \(a\ge x+1+c\). A line through \(P_*\) and a point of weight \(c\) on \(L_*\) has weight at least \(a+c\); hence it must miss the line tolerance and \(b\ge y+1+a+c\). As \(b\le(q+1)c\), these inequalities imply \((q-1)c\ge x+y+2\). Thus \(s\ge a+b\ge2x+y+3+3c\), proving the lower bound.

Conversely let \(c=\lceil(x+y+2)/(q-1)\rceil\), put mass \(a=x+1+c\) at one off-line point and mass \(b=x+y+2+2c\) on a single line, distributed with every point mass at most \(c\). Such a distribution exists because \(b\le(q+1)c\); at least three points have positive mass. This line is strictly heaviest, and the off-line point is the only point passing its tolerance. All lines through that point nevertheless have mass at most \(a+c=b-y-1\). Choosing columns with those multiplicities gives a rank-three code; it has no unit word since every nonzero codeword has weight at least \(\min(a,b-c)\ge2\). Thus even the active-axis condition of the detector model is preserved. Append zero functionals when more than this minimum length is desired. At the minimum length all inequalities are tight, so any extremizer has just the stated off-line mass and the line mass, with the latter distributed under the cap \(c\).

## Symmetric consequence

To force minimax regret at least \(D\ge1\), take \(x=y=D-1\). The exact threshold is \(s=3[D+\lceil2D/(q-1)\rceil]\). Thus the largest possible regret at length \(s\) is
\[
 \left\lfloor\frac{(q-1)\lfloor s/3\rfloor}{q+1}\right\rfloor .
\]
Indeed \(D+\lceil2D/(q-1)\rceil\le\lfloor s/3\rfloor\) is equivalent to \((q+1)D\le(q-1)\lfloor s/3\rfloor\). This recovers \(\lfloor s/6\rfloor\) at \(q=3\), and gives \(\lfloor s/9\rfloor\) at \(q=2\). The asymmetric theorem keeps the exact price of which quotient grade can overrun, rather than taking only their maximum.
