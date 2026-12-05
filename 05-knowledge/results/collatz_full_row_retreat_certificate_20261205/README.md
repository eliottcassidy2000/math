# Exact full-row retreat certificates and the first coefficient crossing

This extends the [signed paired-row inverse braid](https://github.com/eliottcassidy2000/math/commit/f33c6f99554adadb20ce14f94a07c2dbfe5a11de). The classical plus-sheet setting is the distinction between stopping time and coefficient stopping time in [Lagarias's survey, §§2.2–2.3](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=6). The present formulation uses accelerated odd-to-odd steps and an exact backward target guard; it does not assert that a first crossing always exists.

## The row map and the exact guard

For odds prime to three use paired rows \(x=6i+s,\ s=\pm1\) (with the positive portion of the row at zero). If a signed step divides by \(2^a\), the target side is \(s'=\epsilon(-1)^a\). The full row address changes by
\[
2^a i'=3i+c,\qquad c=(3s+\epsilon-2^a s')/6\in\mathbb Z.
\]
With \(i'\) integral and nonnegative (and positive represented integer) this is an exact branch condition: the destination is odd so the factor \(2^a\) is exact. The side alone does not decide it.

Fix a sheet \(\epsilon\) and an ordered list of positive exponents \(a_1,\ldots,a_k\). Use \(A_j=\sum_{\ell\le j}a_\ell,\ Q_j=2^{A_j},\ P_j=3^j,\ B_0=0,\ B_j=3B_{j-1}+Q_{j-1}\). The endpoint equation is
\[
Q_k y=P_k x+\epsilon B_k.
\]
For an odd positive y, all reverse branches are legal iff
\[
Q_k y-\epsilon B_k\equiv0\pmod{P_k}.
\]
To prove it, reduce the difference mod 3 using \(B_k=3B_{k-1}+Q_{k-1}\) to certify the last inverse step, divide out 3, and iterate. Every integral predecessor is positive and odd. Every intermediate odd output is prime to 3 automatically. If the initial source must also be off the zero rail, then among the lifts \(y=y_0+2P_k u\) of the target congruence one and only one u residue modulo 3 is excluded: the corresponding source increases by \(2Q_k\) per lift. Thus the full-word guard costs one modular test and one source-rail check, with no unrecorded intermediate restrictions.

Put \(D_k=Q_k-P_k\). A legal backward match certifies a strict retreat exactly when
\[
\boxed{D_k y>\epsilon B_k}.
\]
Equivalently from the forward address, the test is \(D_k x>\epsilon B_k\). This equivalence follows immediately by eliminating either endpoint. It is an inequality on the **whole row address**; score sign alone is not sufficient on the plus sheet. In consecutive lifts the difference \(x-y\) increments by \(2D_k\), so the stopping boundary is an explicit threshold in the lift coordinate. The entire segment can be split into pieces in any parenthesization: if U precedes V, \(B_{UV}=P_VB_U+Q_UB_V\), with P and Q multiplying. This permits middle-out matching without pretending the temporal steps commute. To certify a retreat by k rather than exactly at k, test the prefix thresholds (on the plus sheet use the smallest \(B_j/D_j\) among \(D_j>0\)).

For example the plus orbit of 27 reaches 23 after 37 odd steps with \(A=59\), \(D=126176846412426125\), and \(B=1100931843921811423\). The check \(D\cdot23>B\), together with the odd-word guard, certifies the later retreat even though the early trajectory grows. Its division exponents are
\[
1,2,1,1,1,1,2,2,1,2,1,1,2,1,1,1,2,3,1,1,2,1,2,1,1,1,1,1,3,1,1,1,4,2,2,4,3.
\]

## Quantitative first-crossing theorem and finite equality for both signs

Let the first coefficient crossing mean the first k with \(Q_k>P_k\). Before it, \(Q_j/P_j\le1\), so
\[
B_k/P_k=\tfrac13\sum_{j<k}Q_j/P_j\le k/3.
\]
For plus, if a first coefficient crossing fails to lower x, then \(x\le k/[3(Q_k/P_k-1)]\), and its target \(y\ge x\) satisfies the same bound. For minus, any real retreat strictly before the first coefficient crossing implies \(x< k/[3(1-Q_k/P_k)]\). Minus always retreats once a coefficient crossing occurs. The classical effective lower bounds for nonzero linear forms \(A\log 2-k\log 3\), as used in the cited survey, put either possible discrepancy inside an effectively bounded polynomial in k. At a sufficiently long first plus crossing at most the least positive lift can fail, since its modulus is \(2^{A_k+1}\). This last type of conclusion is classical for the plus sheet; the paired rows provide a signed inverse and exact lift formulation.

**Exact finite result on an unlimited range of starting addresses.** For every odd \(x>1\) on either sign, if its first coefficient crossing happens within 10,000 accelerated odd steps, then it is precisely its first real retreat. Moreover neither sheet has a real retreat before the coefficient crossing within those 10,000 steps. On plus this earlier-retreat exclusion is immediate by positivity; on minus it is part of the finite check.

For each k from 1 to 10,000, choose the weakest positive coefficient gap: the least A with \(2^A>3^k\) for plus, and the greatest A with \(2^A<3^k\) for minus. Compute the threshold using integer division of \(k\,3^k\) by \(3|2^A-3^k|\). The maximum plus threshold is 7,795,714 at k=9616, A=15241; the maximum minus threshold is 5,079,458 at k=9975, A=15810. All x above these limits are excluded from the corresponding discrepancies by the inequality, so only the finite small starts need direct testing. We checked 3,897,856 odd plus starts and 2,539,728 odd minus starts above 1 through the bounds with no discrepancies. Maximum visited values in the checks were 20,114,203,639,877 and 2,195,383,955,275, both safely exact for binary64 integer operations; the threshold powers are computed with BigInt. See [replay.js](replay.js). Minus paths returning to their start without a retreat can be stopped exactly, because determinism then closes the cycle.

A non-retreating counterexample to the plus conjecture must therefore avoid every coefficient crossing through 10,000 steps, and if its first crossing is later it must be among the bounded exceptional full addresses for that word. The live problem remains to force a crossing or independently force a target below the start for every address. Legality of inverse branches or density of a finite cover cannot fill that hole.
