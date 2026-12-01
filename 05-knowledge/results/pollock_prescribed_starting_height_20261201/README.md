# Inverting the Pollock starting height: one spare term and a split correction

Following the [all-moduli exact-gap construction](../chanpak_pollock_moore_overnight_20261201/POLLOCK-ALL-MODULI.md), we now distinguish three tasks: hit a height exactly, approach a prescribed height from below, and certify that a restricted family cannot be an exact selector.

Write \(F(x)=(x^3-x)/6\); positive summands use \(x\ge2\). A marked pair consists of two length-five lists with equal index sums and square sums. Its height is the lower sum of \(F\)'s and its gap is the difference of the two sums. All indices below are integers. Repeated indices are allowed unless stated otherwise.

**Results.**
1. For every fixed \(h,m\ge1\) and \(r\bmod m\), for all sufficiently large real \(N\), there is a marked pair of gap \(h\) at \(H\equiv r\bmod m\) with \(0\le N-H=O_{h,m}(N^{4/9})\). Four active indices set the exact gap, independently of a shared fifth summand. The matched edits are all \(\pm1\) or 0. The exponent comes from two successive cubic inversions.
2. If a gap admits a triple trade, two spare terms bring the error down to \(O_{h,m}(N^{8/27})\). A finite divisor test finds exactly which gaps admit this route, and every odd gap fails it. Separately, a split quadratic form lets the **shape** move without touching the gap, giving exponent \(1/3\) with just one spare term for the fixed edit \((1,9,-5,-5,0)\) at gap 20.
3. A finite bank of bounded matched edits cannot prescribe gap-1 heights exactly on a positive-density set: for each fixed bound \(D\ge1\), the number of reachable heights up to \(X\) is \(X^{2/3+o(1)}\). This is sharp and includes arbitrary starting shapes, not just these constructors. It does not exclude unbounded edits or representations without the equal-moment requirement.

## 1. Curvature transfer and the spare site

Factor \(h=ab\) with \(a,b>0\) (take \(a=1,b=h\) if necessary). Define the four active indices by
\[
X=(t,t-a-b,t+1-a,t+1-b),\qquad
Y=(t+1,t+1-a-b,t-a,t-b),
\]
and append the same index \(s\) to both. The first moments agree; the square-sum difference is \((2t+1)+(2t-2a-2b+1)-(2t-2a+1)-(2t-2b+1)=0\). For the height use \(F(z+1)-F(z)=z(z+1)/2\); its mixed difference at spacings \(a,b\) is \(ab\). Equivalently, for \(a=1\), the centered pair replaces a double at one site and a double replaces a centered pair \(h\) places away; \(F(z-1)+F(z+1)-2F(z)=z\). The two lists of four are reflections of one another about their common mean \(v=t+(1-a-b)/2\). Their centered cube sums are opposite and differ by \(6h\), so \(6\sum F(X_i)=4v^3+A v-3h\), where \(A=3\sum_i(X_i-v)^2-4\). Balanced factors reduce the initial offset; if \(a,b\ge2\) and \(|a-b|\ge2\), the eight active indices are distinct. Choosing \(s\) outside them gives nine distinct indices, not ten.

### A local lemma, including the reducible cases

For \(p\ge5\), any \(A,B\in\mathbb F_p\) and \(k\in\{3,4\}\) admit a nonsingular affine solution to
\[
s^3-s+kv^3+Av=B.
\]
For \(p=5,7,11,13\) this is the finite loop in [replay.py](replay.py), testing every \(A\) and every output \(B\), excluding simultaneous zeros of \(3s^2-1\) and \(3kv^2+A\). For \(p\ge17\), if the projective cubic is geometrically irreducible, its normalization has genus at most 1; by the [Hasse–Weil bound](https://www.ams.org/journals/bull/1949-55-05/S0002-9904-1949-00952-4/), at least \(p+1-2\sqrt p\) rational points are available. Remove at most three at infinity (the leading binary form is separable) and at most two over a singularity of an irreducible cubic. If geometrically reducible it has a line factor over the algebraic closure. A vertical line is impossible, so substitute \(s=\alpha v+\beta\). The cubic and quadratic coefficients give \(\alpha^3=-k,\ \beta=0\); the linear and constant coefficients give \(\alpha=A,\ B=0\). In particular the line is defined over \(\mathbb F_p\). The derivative in \(s\) on that line is nonzero except at at most two places.

Thus Hensel lifting works for all \(p\ge5\), in whichever coordinate has nonzero derivative. At 2 and 3 hold \(t\) fixed and lift with \(s=2u\) or \(s=3u\) respectively: \(F(2u)=(4u^3-u)/3\), \(F(3u)=(9u^3-u)/2\), both permutation polynomials modulo their respective prime powers by linear reduction and unit derivative. CRT yields residue classes for \(s,t\) modulo \(L=m\gcd(m,6)\); \(F\) has period \(L\bmod m\) by expanding \(F(x+L)-F(x)\). The proof works for any fixed list of three or four indices translated by \(t\): subtract its mean and the coefficient of the square term disappears. This version is used in §2.

### The one-sided selector

Start with the positive base \(t_0\) in its progression and put \(P(t)=\sum F(X_i)\). Let \(s\) be the largest allowed filler with \(F(s)\le N-P(t_0)\). Then \(P(t_0)\le N-F(s)\le P(t_0)+O_m(N^{2/3})\), since a cubic has gaps of order \(s^2\). Advance \(t\) in its progression as far as the residual permits. Now \(t=O_{h,m}(N^{2/9})\), so the slack is at most \(P(t+L)-P(t)=O_{h,m}(N^{4/9})\). This construction really does prescribe an interval and a residue simultaneously while preserving the exact gap. It does not prescribe equality to an arbitrary target.

## 2. A split form gives a quadratic correction inside the residual

Here is a different four-site transfer:
\[
\begin{aligned}
X&=(w-7u,\ w+3u-4,\ w+5u+3,\ w-u+3),\\
Y&=X+(1,9,-5,-5).
\end{aligned}
\]
Both moment identities hold identically. The shape direction \((-7,3,5,-1)\) has sum zero, is orthogonal to the edit, and has zero *edit-weighted* square sum. The lower height and gap are
\[
P(w,u)=P(w,0)+(42w+21)u^2+42u-32u^3,\qquad
P(w,0)=(2w^3+3w^2+49w-6)/3,\qquad \sum F(Y_i)-P(w,u)=20.
\]
The four active indices stay positive for \(w\) large and \(0\le u\le w/14\). First apply the local lemma to \(P(w,0)+F(s)\), choose \(s\) greedily, and choose \(w\) greedily from its progression with \(P(w,0)\le N-F(s)\). The remaining slack is \(O_m(w^2)\). Vary \(u\) on the progression \(0,L,2L,\ldots\), so the residue remains fixed. The correction is increasing on the above interval, and reaches any slack of order \(w^2\) from below with \(u=O_m(\sqrt w)\), within a final step of size \(O_m(w^{3/2})\). Since \(w=O_m(N^{2/9})\), the final error is \(O_m(N^{1/3})\). For \(N=1{,}000{,}000{,}000{,}001\) with no congruence restriction, the replay obtains \(999{,}999{,}973{,}020\to999{,}999{,}973{,}040\).

The split mechanism is visible algebraically: for edits \(e=(1,9,-5,-5)\), \(\prod e_i=225\) is a square and \(\sum e_i^3=480=24\cdot20\). Under centering (next section) this leaves a homogeneous binary form with rational null lines. Choosing one line changes the shape instead of merely shifting it. This is a route to try for other gaps; it is not available for gap 1 with four active bounded edits.

## 2a. A second spare term, when the gap has a triple seed

Write the two monic root polynomials for a triple trade. Equal first and second moments give equal leading three coefficients, and the tetrahedral gap \(h\) means that the upper polynomial is the lower one minus \(2h\). Translate one lower root to zero. The upper roots \(a,b,c\) then satisfy \(abc=2h\), so there are finitely many signed factor triples to test. For each, put \(S=a+b+c,\ Q=a^2+b^2+c^2\). The other two lower roots are \((S\pm\sqrt{2Q-S^2})/2\); check that both are integral. This is exhaustive and translation makes all indices positive. No odd \(h\) can pass (see §3). All pronic gaps \(h=j(j+1)\) with \(j\ge1\) pass, via lower indices \((t+j,t-j-1,t+1)\) and upper \((t+j+1,t-j,t-1)\); direct expansion gives the gap and both moments. The divisor test also finds nonpronic gaps, e.g. \(70\) from \((0,9,12)\to(2,5,14)\).

Append two common fillers. Fix the residue of the first filler; on the translated triple and second filler apply the local lemma with \(k=3\). Greedy inversion in the order first filler, second filler, translated triple takes the successive residual exponents \(2/3,\ 4/9,\ 8/27\). At gap 20, which also admits the independent split mechanism, the triple route gives \(999{,}999{,}996{,}885\to999{,}999{,}996{,}905\) for the same target \(1{,}000{,}000{,}000{,}001\). Thus the two routes trade edit structure against the number of free fillers.

## 3. Why a fixed edit bank cannot be an absolute gap-1 inverse

Let \(e=Y-X\) after some matching and let \(z=2X+e\) on its active coordinates. The equalities become
\[
\sum e_i=0,\qquad \sum e_i z_i=0,\qquad
\sum e_i z_i^2=8h-\tfrac13\sum e_i^3.
\]
There is always one free translation: subtract a common value from \(z\). On the hyperplane \(\sum e_i z_i=0\) the radical of the diagonal form is exactly the constant vector, since all active weights are nonzero. On quotienting, \(k\) active terms leave a nondegenerate form of rank \(k-2\). With heights bounded by \(X\) and \(h=1\), all index sizes are \(O(B)\) for \(B=X^{1/3}\).

* At most two active coordinates cannot give a nonzero gap. Three active coordinates cannot give **any odd gap**. Indeed the monic cubics with the three indices as roots have identical linear and quadratic coefficients and differ by the constant \(\pm2h\) by Newton's identities. Evaluating at each root gives a product of three cross-differences of 2-adic valuation exactly one. Thus each root has exactly one opposite-list root of its parity (counting multiplicities). If a list used both parities, the other list would have exactly one root of each parity, not three. If the list were all one parity, the other list would have one root of that parity, and that root would have three partners of its parity instead of one.
* With four active coordinates, the binary quotient can be split only if \(\prod e_i\) is a rational square: eliminate \(z_1\) after subtracting \(z_4\) and the determinant is \(-e_2e_3e_4/e_1\). The binary norm equation on the right-hand side can have a free line only when the right side is zero. For \(h=1\) this demands \(\sum e_i^3=24\), equivalently \((e_1+e_2)(e_1+e_3)(e_2+e_3)=-8\). The absolute factor patterns are \((1,1,8),(1,2,4),(2,2,2)\); the middle pattern has odd sum and cannot occur. Reconstructing the edits from the other two gives, up to permutation, \((5,3,-4,-4)\) and \((3,-1,-1,-1)\). Their products 240 and \(-3\) are not squares. Hence the zero right-hand side gives only the zero quotient vector. For nonzero right-hand side a fixed binary quadratic form has \(O_{e,\epsilon}(B^\epsilon)\) solutions in a box of side \(O(B)\). Multiplying by the \(O(B)\) translations and \(O(B)\) choices for the spare index gives \(O_{e,\epsilon}(B^{2+\epsilon})\).
* With five active sites, rationally diagonalize the ternary quotient and clear denominators in the coordinates. Slice by one coordinate; all but at most two of the \(O(B)\) slices give a binary norm equation with nonzero right-hand side of size \(O_e(B^2)\). The same bound, uniform for these right-hand sides, gives \(O_{e,\epsilon}(B^{1+\epsilon})\) total; each exceptional slice contributes at most \(O(B)\), on up to two lines. Translate back in \(O(B)\) ways to get \(O_{e,\epsilon}(B^{2+\epsilon})\).

For the binary estimate, after a fixed linear substitution and scaling it suffices to bound \(x^2-dy^2=n\ne0\) for a fixed integer \(d\ne0\). If \(d\) is a square use factorization. Otherwise \(x+y\sqrt d\) generates an integral ideal dividing \((n)\) in the quadratic field. There are \(O_\epsilon(|n|^\epsilon)\) such ideals by prime ideal factorization and the usual divisor bound. Generators of any one ideal differ by units. In the real case the absolute value of a generator under one embedding lies in \([c/B,CB]\) (the norm is nonzero and the other embedding is \(O(B)\)); a fixed discrete unit group supplies \(O(\log B)\) generators in that multiplicative window. In the imaginary case there are only finitely many units. These bounds absorb the logarithm. Taking a union over the finitely many allowed edit vectors gives \(O_{D,\epsilon}(X^{2/3+\epsilon})\).

Sharpness of the exponent already follows from §1 for \(h=1\). Vary \(s,t\) over intervals \(\asymp B\) chosen small enough to keep the height at most \(X\). There are \(\asymp B^2\) ordered choices. In an off-diagonal collision, \(t,t'\) determine a nonzero value of \(6(F(s')-F(s))=(s'-s)(s'^2+s's+s^2-1)\). Each divisor \(s'-s\) fixes at most one positive pair because the second factor is increasing when both indices increase. Thus the collision count is \(O_\epsilon(B^{2+\epsilon})\), and Cauchy–Schwarz gives \(\gg_\epsilon B^{2-\epsilon}\) distinct heights. The same reasoning even gives this lower bound in each fixed residue class using the local progressions.

## 4. Exact solver and a finite test

The [Python exact selector](replay.py) queries a given \(N,h\) via a 3+2 meet-in-the-middle, joining exact sums \(N,N+h\) on the two moments. It can impose all ten indices distinct, or instead minimize maximum matched edit. Sorted matching minimizes the maximum absolute difference: crossing matches can be uncrossed without increasing the larger distance. The [C++ census](census.cpp) does all starting heights through 100,000 for gap 1 in a single sorted run. It enumerates 13,512,045 unordered five-positive representations up to 100,001, with repetitions allowed, and joins consecutive heights having the same two moments.

| Starts tested | Any marked pair | Unit edits suffice | All ten indices distinct possible |
|:--|--:|--:|--:|
| 1–1,000 | 137 | 112 | 0 |
| 1,001–10,000 | 965 | 568 | 72 |
| 10,001–100,000 | 10,311 | 2,863 | 3,403 |

First ten-distinct start: \(2652\), lists \((2,6,10,16,22)\) and \((3,5,9,18,21)\). At \(93{,}351\) the exact minimum edit is 25, realized by \((14,15,17,65,65)\to(2,22,36,40,76)\). A missing marked pair does not mean either individual integer fails ordinary Pollock. The natural next exact-height test is to let the edit vector depend on \(N\), or relax equal moments before asking for an absolute selector. The local lemma alone cannot promote these results to ordinary Pollock or to a Chan–Pak construction.
