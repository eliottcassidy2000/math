# Eight-term octahedral bounds: a finite lift and an unbounded divisor construction

**Proved here:** eight positive octahedral numbers suffice for every positive integer through **2,476,106,562,805,790,335,636,126,518**. A different four-pair construction gives eight on an explicitly described unbounded family in each parity, without using the ninth residue-setting term. The general eight-term bound is not proved; the repository’s [global bound remains nine](../pollock_octahedral_nine_dyadic_20261201/). Pollock asks for seven, which [Brady](https://arxiv.org/abs/1509.04316) proves above $e^{10^7}$.

## 1. The finite eight-term lift

Start with the [previous seven-term graph certificate](../pollock_graph_cancellation_and_billion_seed_20261203/) through \(L_7=4{,}796{,}639{,}237{,}271{,}682{,}143\). Put \(O(a)=(2a^3+a)/3\) for \(a\ge0\). If \(O(a)\) is the largest denomination at most \(N\), the residual is bounded by \(O(a+1)-O(a)-1=2a(a+1)\). Thus every \(N\le O(A+1)-1\) costs at most eight when \(2A(A+1)\le L_7\). The exact last \(A\) from this inequality is \(1{,}548{,}650{,}902\), giving the stated finite endpoint. No assumption about what happens beyond that endpoint is used.

### A miniature independent check below the old analytic shell

Put \(O(a)=(2a^3+a)/3\) for \(a\ge0\), and \(g(a)=O(a)-O(a-1)=2a(a-1)+1\) for \(a\ge1\). The vertices are nonnegative heights. A move subtracts one positive \(O(a)\) without going below zero. In the induced graph through \(L=340000\), compute shortest-path layers by the exact recurrence \(B_0=\{0\}\), \(B_{j+1}=(\bigcup_{a\ge0}(B_j+O(a)))\cap[0,L]\). The attached replay finds 180 misses in layer five, all at most 11579. Layer six misses just
\[
E=\{17,35,55,61,73,79,80,200,206,213,225,309\}.
\]
Layer seven covers the seed.

For \(L<N<O(406)\) take the largest \(a\) with \(O(a)\le N\), so \(79\le a\le405\). The residual \(r=N-O(a)\) is at most \(g(a+1)-1\le L\). If layer five misses \(r\), instead take \(O(a-1)\). The new residual is at least \(g(79)=12325>11579\), and at most \(11579+g(405)\le L\). Thus six terms suffice through \(O(406)-1=44615745\) outside \(E\), and seven suffice at \(E\).

Now for every \(N<45097156608\), the ordinary greedy residual never exceeds \(33186804\). Indeed, the worst completed gap and the last partial gap suffice to bound it: \(w=\max\{i:O(i)\le45097156607\}\), and the maximum is \(\max\{g(w)-1,45097156607-O(w)\}\). This is inside the lifted six-term graph. The one added edge costs one term, giving seven outside the greedy preimages of \(E\) and **eight everywhere** below the shell. One may also try the predecessor at a greedy preimage of \(E\), but it isn't needed for the global result.

## 2. Two different ways to delete the ninth term at arbitrarily large heights

In the old construction, one port \(O(t)\) sets the residue modulo \(4n\). Instead, start with a divisor \(n\) of \(N\) near its cube root. The parity of \(N\) dictates whether the asymmetric pair has integer or half-integer center; this itself supplies the port condition.

**Even case.** Suppose \(n\ge4096\), \(3\nmid n\), \(4n\mid N\) and \(463n^3\le N\le7102n^3\). Choose \(k=7\) in the interval \([463,1833]n^3\) or \(k=11\) in \([1780,7102]n^3\). Put \(B=2O(kn)+6O(n)\), so \(B\equiv0\pmod{4n}\), since \(3B/n=4(k^3+3)n^2+2(k+3)\). With \(S=(N-B)/(4n)\) the endpoints guarantee \(4k\le S\le k^3n^2\). Let \(G=\{1,2,3,5,6\}\bmod8\). For \(k=7,11\), choose \(x\equiv0\bmod4\) when \(S\in G\), \(x\equiv1\bmod4\) when \(S\equiv0,4\), and \(x\equiv2\bmod4\) when \(S\equiv7\). Take the largest such \(x\) with \(kx^2\le S\). Then \(x\le kn\), and \(R=S-kx^2\) has residue in \(G\) and \(0<R<8k^2n+16k\le n^2\). Gauss–Legendre writes \(R=y_1^2+y_2^2+y_3^2\) with \(|y_i|\le n\). Four applications of \(O(a+x)+O(a-x)=2O(a)+4ax^2\) give eight terms with no port.

**Odd case.** Suppose \(N,n\) are odd, \(n\ge4096\), \(3\nmid n\), \(n\mid N\), and \(127n^3\le N\le1468n^3\). Keep three pairs centered at \(n\), but require the other pair's *index sum* to be \(kn\) with \(k\) odd. For odd \(s\) its value is
\[
O((s-1)/2-x)+O((s+1)/2+x)=D(s)+4s\,T(x),\quad
D(s)=(s^3+5s)/6,\quad T(x)=x(x+1)/2.
\]
Here \(0\le x\le (s-1)/2\). The baseline \(B=6O(n)+D(kn)\) satisfies \(B/n\equiv k+2\pmod4\), including for \(3\mid k\). Indeed, \(6O(n)/n=4n^2+2\). If \(3\nmid k\), \((kn)^2\equiv1\pmod{24}\) gives \(D(kn)/n\equiv k\pmod4\); if \(3\mid k\), use \(((kn)^2+5)/2\equiv3\pmod4\) after extracting the factor \(k/3\).

Choose \(k\equiv N/n-2\pmod4\), from either branch in the following table:
\[
\begin{array}{c|ccccc}
k&9&13&7&11&15\\
\text{height interval in units of }n^3 &[127,490]&[371,1468]&[63,232]&[227,891]&[568,2253].
\end{array}
\]
Each branch covers the whole required band. Substitution at the endpoints gives
\(kT(15)\le S=(N-B)/(4n)\le kT((kn-1)/2)\).
The 16 values \(T(0),\dots,T(15)\) meet every residue modulo 8. Choose a residue class of \(x\bmod16\) with \(S-kT(x)\equiv1\pmod8\), then the largest nonnegative \(x\) in it satisfying \(kT(x)\le S\). The endpoints imply \(x\le(kn-1)/2\) and \(0<R=S-kT(x)<k(16x+136)\le8k^2n+136k\le n^2\). Apply Gauss–Legendre to \(R\) as in the even case. This uses a *triangular* offset for the fourth pair instead of a square, and uses exactly the same eight slots. Zeros in either construction may be omitted.

At the upper offset endpoint the asymmetric pair itself becomes a singleton: \(O(2kn)\) in the even case, \(O(kn)\) in the odd case. This gives a direct seven-term subfamily whenever subtracting that singleton and \(6O(n)\), and dividing by \(4n\), leaves a nonnegative three-square integer at most \(n^2\). In particular the ninth-term saving is not restricted to a finite search. The divisor hypothesis is real: it does not cover large odd primes, so this construction does not close the global gap.

## 3. Seven terms can escape every equal-center dyadic chart

Let \(q\ge512\) be a power of two, and consider all heights in
\[
|N-18q^3|\le9q^2,\qquad N\equiv3q\pmod{4q}.
\]
None is representable by three pairs all centered at a power of two \(c\), with nonnegative indices, plus one free term \(O(t)\). Indeed the paired part lies in \([6O(c),16c^3+2c]\). The permutation \(O\bmod 4c\) forces the following:
* \(c>q\): the paired minimum is at least \(32q^3\), already too large.
* \(c=q\): \(t\equiv3q\pmod{4q}\), so even the first singleton choice and the pair minimum overshoot.
* \(c=q/2\): \(t\equiv0\pmod{2q}\). At \(t\le2q\) even the paired maximum undershoots; at \(t\ge4q\) the singleton overshoots.
* \(c\le q/4\): \(t\equiv2c\pmod{4c}\), while \(3q\equiv0\pmod{4c}\). If \(t\ge3q+2c\), the singleton is already more than \(18q^3+36q^2c\). For \(t\le3q-2c\), adding the largest paired contribution gives at most \(18q^3-36q^2c+24qc^2+(32/3)c^3+q+(4/3)c<18q^3-9q^2\).

The window does contain explicit seven-term values. For any \(0\le b\le q/12\), choose the nearest integer \(a\) to \(\sqrt{(q^2-110b^2)/2}\). Use the indices
\[
q+9b,\ q+5b,\ q+b,\ q-8b,\ q-7b,\ 2q+a,\ 2q-a.
\]
All are positive. The pentad offsets have zero first and third moments and sum of squares 220. As a result the sum is \(14q^3+3q+4q(110b^2+2a^2)\), which lies in the window by nearest-integer rounding. For \(q=512,b=1\) this gives \(2{,}416{,}031{,}232\). Even \(b=0\) works, so unequal centers are already sufficient for this separation; the nonlinear pentad gives further moves within the same forbidden window. This is an obstruction to one seven-term construction, not an octahedral exceptional value.
