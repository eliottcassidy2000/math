# One ascending path through 61 quadrillion tetrahedral diagrams

**FINITE-EXACT.** For every height \(1\le n\le 61{,}059{,}882{,}188{,}714{,}091\), one can choose a partition \(D_n\) of \(n\) into at most five positive ordinary tetrahedral numbers so that \(D_n,D_{n+1}\) share a positive row length. All choices belong to one ascending path. In a five-slot representation padded with zeros, at most four rows change at each step. Row indices and the number of Ferrers cells that move can be large. In particular this gives five-term coverage **256,000,000,001** heights beyond the previous inclusive endpoint \(61{,}059{,}626{,}188{,}714{,}090\).

The input certificate is the full interval \([L,U]=[343{,}868,256{,}000{,}000{,}000]\) of sums of at most four tetrahedral numbers. Its original pair computation found the exact 241 holes below 64 billion and its segmented calculation found no subsequent holes through \(U\). The new computation verifies the ascending path using a small table of signed differences, without enumerating the path diagram by diagram. [Four-term input certificate](../pollock_dual_solids_eight_bridge_20261203/README.md) · [Ascending path checker](shells_check.py)

## Holding one row, then changing it

Write \(T_a=\binom{a+2}{3}\), \(g_a=T_{a+1}-T_a=\binom{a+2}{2}\), and allow \(T_0=0\) as padding. Whenever \(L\le n-T_a\le U\), there is a diagram at \(n\) with row \(T_a\). Any selections through a consecutive run of these heights share \(T_a\). The difficulty in moving from \(a\) to \(a+1\) is that an arbitrary pair of choices at their boundary can be disjoint.

Fix a second row \(t=T_{127}=349{,}504>L\). We find \(A_a,B_a\), each a sum of at most three tetrahedral numbers, satisfying
\[
A_a-B_a=g_a-1.
\]
Put \(H_a=T_{a+1}+t+B_a-1\). At \(H_a\) use the row \(T_a\), the row \(t\), and the rows summing to \(A_a\). At \(H_a+1\) use \(T_{a+1},t\), and the rows summing to \(B_a\). The two diagrams share the positive row \(t\). The choices on either side of them can use the appropriate shell row \(T_a\) or \(T_{a+1}\).

To produce the signed difference for all the required gaps, take the largest tetrahedral number \(x\le g_a-1\), then the largest \(y\le g_a-1-x\), and put \(r=g_a-1-x-y\). For any input up to \(U\), the first greedy residual is at most \(66{,}545{,}415\); the second is at most \(270{,}479\). These bounds follow because below any coin the previous greedy block has length equal to the adjacent triangular gap, and the gaps increase.

**FINITE-EXACT correction table.** For every \(0\le r\le270{,}479\) there is a tetrahedral number \(z\ge r\) with \(B=z-r\le293{,}827\) a sum of at most three tetrahedral numbers. The checker enumerates all triples of coins up to this cap and scans the interval \([r,r+293{,}827]\) for \(z\). With minimal such \(B\), the cap is attained at \(r=268{,}648\) and \(z=562{,}475\). Set \(A_a=x+y+z,\ B_a=B\).

For \(1\le a\le715{,}539\), the resulting bridge heights are separated by at least two. Both endpoints of each intervening shell have residual in \([L,U]\), so every intervening height does too. These inequalities are checked exactly for each of the 715,539 shell changes. The largest \(B_a\) on this list is \(171{,}408\). The last bridge in this family has lower height \(61{,}059{,}370{,}189{,}246{,}080\).

## Passing the last isolated hole

For the next change, take \(a=715{,}540\), \(g_a=255{,}999{,}819{,}111\) and replace the bridge row by \(T_{100}=171{,}700\). The same greedy correction gives \(B_a=5{,}426\). The outgoing shell residual at the lower diagram is \(g_a+171{,}700+5{,}426-1=255{,}999{,}996{,}236\le U\). The incoming residual is \(177{,}126\). From there through \(U\), only \(343{,}867\) fails the four-term test. The prefix bitset independently finds the last two holes \(148{,}437,343{,}867\).

The following three diagrams cross that exceptional height. All three keep \(T_{27}=3{,}654\). The outside diagrams also keep the new shell row, so the path can join them from both sides.

| Height relative to \(T_{715541}\) | Five positive tetrahedral row lengths |
|---:|---|
| \(343{,}866\) | \(T_{715541},\ 3{,}654,\ 62{,}196,\ 62{,}196,\ 215{,}820\) |
| \(343{,}867\) | \(T_{715540},\ 3{,}654,\ 255{,}335{,}176{,}404,\ 285{,}129{,}390,\ 379{,}853{,}530\) |
| \(343{,}868\) | \(T_{715541},\ 3{,}654,\ 364,\ 22{,}100,\ 317{,}750\) |

Indeed the four rows besides the shell row total \(343{,}866\), \(256{,}000{,}162{,}978=g_a+343{,}867\), and \(343{,}868\), respectively. The checker verifies the sums and membership of each entry in the ordinary tetrahedral sequence. Holding \(T_{715541}\) to residual \(U\) now reaches \(T_{715541}+U=61{,}059{,}882{,}188{,}714{,}091\).

## Joining the prefix and absorbing a prescribed diagram

For the prefix through \(343{,}870\), carry a row from the four possible values \(1,4,10,20\). At height \(n\), an incoming row \(x\) can continue as outgoing row \(y=x\) if \(n-x\) is a sum of at most four tetrahedra. If \(x\ne y\), the condition is that \(n-x-y\) be a sum of at most three. The checker computes these two sumsets by bit shifts and propagates the set of reachable outgoing rows beginning with row 1 at height 1. Row 1 is reachable at \(343{,}870\), which has residual \(343{,}869\in[L,U]\) in shell \(a=1\). Keeping row 1 joins the prefix to the first scheduled bridge. Restricting the same recurrence to the first two or three possible row values fails at 108 or 444 respectively.

There is also a way to enter the shell schedule starting with **any prescribed diagram of one million** having at most five tetrahedral rows. Choose its least positive row \(q\). Since one million is not itself tetrahedral, \(q\le500{,}000\) and \(10^6-q\in[L,U]\). Hold \(q\) through
\[
m=T_{2000}+T_{156}+q,\qquad T_{156}=644{,}956 .
\]
All these heights have their residual after subtracting \(q\) in \([L,U]\). At \(m\) use those three displayed rows. The bound \(T_{156}>t+293{,}827\) gives \(m>H_{1999}+1\). The bound \(T_{156}+500{,}000<g_{2000}\) gives \(m<H_{2000}\). Thus the three-row diagram also belongs to the interior of the existing \(T_{2000}\) shell and can continue with its row \(T_{2000}\). This supplies a suffix from every possible starting diagram at the prescribed height.

Run \(\texttt{python3 -B shells_check.py}\) in this directory. The finite endpoint and the shared-row condition leave the unrestricted five-term Pollock conjecture open.
