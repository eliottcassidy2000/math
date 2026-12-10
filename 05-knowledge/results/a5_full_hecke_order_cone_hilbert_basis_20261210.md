# The full A5 Hecke-order cone has nine rays and thirteen integral generators

The [marked A5 charts](https://app.slack.com/archives/C0CR5PHT4LR/p1796871632859599) separate the golden pair, and the [six-ray cone on the slice \(\operatorname{ord}\zeta=0\)](https://app.slack.com/archives/C0CR5PHT4LR/p1796871689956219) describes the remaining formal ambiguity there. Keeping the principal order changes the answer: a negative 4-dimensional order is now also formally possible, but only paid for by a principal zero together with golden zeros. The full integral cone has a simple Hilbert basis.

Use signed orders \((t,a,b,c,d)\) for \((1,3,3',4,5)\) at a point in the critical strip; in particular \(t=\operatorname{ord}\zeta\) for an \(A_5\) extension of \(\mathbb Q\) (replace it by the base field zeta order in general). This note classifies only constraints from positivity of induced linear-character Hecke orders, not realizability of any pole pattern. The complete inequalities are
\[
 \boxed{\quad
 t\ge0,\quad d\ge0,\quad t+c\ge0,\quad
 a+b\ge0,\quad a+b+c\ge0,\quad
 a+c+d\ge0,\quad b+c+d\ge0 .
 \quad}
\]

## All subgroup probes

The maximal subgroups \(A_4,D_{10},S_3\) and hence all subgroup types used below follow from the [GAP/ATLAS A5 table metadata](https://www.math.rwth-aachen.de/homes/sam/ctbllib/ctbltoc/data/A5.html). The rows below are the distinct linear-character inductions, written as order readings (choose either conjugate mark when the rows agree):
\[
\begin{array}{c|l}
H&\text{induced linear-character readings}\\\hline
A_5&t\\
A_4&t+c,\ d\\
D_{10}&t+d,\ a+b\\
S_3&t+c+d,\ a+b+c\\
V_4&t+c+2d,\ a+b+c+d\\
C_5&t+a+b+d,\ a+c+d,\ b+c+d\\
C_3&t+a+b+2c+d,\ a+b+c+2d\\
C_2&t+a+b+2c+3d,\ 2(a+b+c+d)\\
1&t+3(a+b)+4c+5d
\end{array}
\]
For a direct check, the character columns at \(1,2,3,5_A,5_B\) are obtained from \(3=(3,-1,0,\phi,1-\phi)\), its golden swap, \(4=(4,0,1,-1,-1)\) and \(5=(5,1,-1,0,0)\). Average against the linear character on the listed subgroup. For instance the \(S_3\) reflection sign gives \(a+b+c\), which is redundant only when nonnegativity of \(c\) is already known. The seven boxed inequalities are actual rows. All other rows are nonnegative combinations: for example \(t+3(a+b)+4c+5d=(t+c)+3(a+b+c)+5d\), and the two \(C_3\) rows use \(t+c\) and/or \(a+b+c\) plus \(d\). This proves completeness.

## Rays and the integer difference

On \(t=0\) the six rays are the \(a,b\) axes and the four golden trades:
\[
 (-1,1,1,0),\ (1,-1,1,0),\
 (-1,1,0,1),\ (1,-1,0,1)
\]
displayed in \((a,b,c,d)\) coordinates. On \(c\ge0\), any additional \(t\) splits off along the \(t\)-axis. For \(c<0\) write \(r=-c>0\); then \(t\ge r\), and the conditions on \((a,b,d)\) are
\[
 d\ge0,\quad a+b\ge r,\quad a+d\ge r,\quad b+d\ge r .
\]
At \(r=1\) the only vertices are \((a,b,d)=(1,1,0)\) and \((1/2,1/2,1/2)\), by intersecting active planes. Its recession cone consists of the already-listed \(c=0\) directions. Setting \(t=r\) gives the two additional primitive pole rays
\[
                   (1,1,1,-1,0),\qquad (2,1,1,-2,1).
\]
The \(t\)-axis is extreme since a contribution with \(c<0\) forces \(a+b>0\), and the six rays at \(t=0\) stay extreme because \(t\ge0\) throughout. The two negative-\(c\) rays are extreme by the normalized vertex description and \(t=r\). This gives nine rays.

The **Hilbert basis** of integral order vectors consists of those nine primitive rays and four additional elements:
\[
 \begin{gathered}
 (0,0,0,1,0),\quad (0,0,0,0,1),\\
 (1,1,0,-1,1),\quad (1,0,1,-1,1).
 \end{gathered}
\]
For \(c\ge0\), remove any negative golden order by its opposite golden swap, paying from \(c,d\), and finish with the five nonnegative coordinate axes. For \(c<0\), remove excess \(t-r\) by the \(t\)-axis. If \(a<0\), remove \(-a\) copies of the golden swap \((-1,1,0,1)\), with \(t=0\). The inequalities ensure \(b,d\ge r-a\), so the residual has \(a=0,b,d\ge r\); the other negative golden case is symmetric. Thus assume \(a,b,d\ge0\). For \(r\ge2\) and all three positive, remove one copy of \((2,1,1,-2,1)\), which lowers \(r\) and all pair budgets by two. If any coordinate is zero, the other two are at least \(r\), and remove the corresponding \(r=1\) two-ones vector repeatedly. When \(r=1\), at least two coordinates are positive, so one such vector suffices and the remainder has \(r=0\). This generates every integral order vector.

The primitive rays are indecomposable. For the two extra axes at \(t=0\), a nontrivial decomposition into opposite golden swaps would consume at least two units of the \(c+d\) budget. For an extra \(r=1\) vector, the budget \(t=1\) forces a unique negative-\(c\) summand of \(r=1\), with every other summand at \(t=c=0\). Since \(a+b=1\), those other summands have golden sum zero. Spending any of \(d=1\) would force both golden orders of the negative-\(c\) summand to be at least one, impossible; with \(d=0\) the other summands and their golden parts must vanish. This proves indecomposability and the exact count thirteen.

In particular \(c<0\) forces both \(t\ge -c\) and \(a+b\ge -c\); when \(d=0\) it forces each of \(a,b\ge -c\). The new charge is an exact principal-to-4-dimensional transfer constraint, distinct from the golden swap ambiguity on the \(t=0\) slice.
