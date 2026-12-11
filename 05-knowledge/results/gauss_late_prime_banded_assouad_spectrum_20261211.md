# Exact, nonmonotone Assouad spectrum of banded late-prime addresses

December 11, 2026. This computes the missing small-\(\theta\) behavior on the explicit separated subtree from [Weil's late-prime dimension calculation](https://github.com/eliottcassidy2000/math/commit/0f040a4b41d01665fc2d4363e6cddaab9679665c). It also gives lower bounds for each full fixed-prefix class. The Assouad spectrum uses \(r=R^{1/\theta}\) as in [Fraser–Yu](https://arxiv.org/abs/1611.08857).

Fix \(\tau>1\), \(\alpha>\tau+1\), a finite increasing prime prefix, and a sufficiently large \(P_0\). Let \(P_j=P_0^{\alpha^j}\) for \(j\ge1\), and take exactly one prime from each \([P_j,2P_j]\). The resulting compact set \(K_\alpha\) consists of sums of the fixed prefix and \(\log(p/(p-1))\) for the chosen primes. All branches meet the late-prime requirement \(p_{\rm next}\ge B^\tau\), where \(B\) is the product of \(p-1\) over the prefix so far: before band \(j\), \(\log B\le \log P_j/(\alpha-1)+O(j+1)\). The strict slack in \(\alpha-1>\tau\) absorbs the error, starting at the first band.

Define
\[
I_\alpha=\bigcup_{j\in\mathbb Z}[\alpha^j,2\alpha^j],\qquad q=1/\theta.
\]
Then
\[
\boxed{\displaystyle \dim_{\rm A}^\theta K_\alpha
 =\max_{1\le s\le\alpha}
   \frac{|[s,qs]\cap I_\alpha|}{(q-1)s}.}
\]
The maximum is a finite comparison: include \(1,\alpha\) and the points in this range where either \(s\) or \(qs\) hits a band endpoint. On each resulting interval the ratio is a constant plus a constant times \(1/s\).

In particular the spectrum is 1 exactly for \(\theta\ge1/2\), and its minimum is \(\alpha/[2(\alpha-1)]\), attained exactly at \(\theta=\alpha^{-k}\) for positive integers \(k\). Thus it is not monotone, and has infinitely many strict minima accumulating at zero. For \(\alpha=3\) the values at \(\theta=1/9,1/6,1/3,2/5,1/2\) are, respectively, \(3/4,4/5,3/4,5/6,1\). This example is valid for \(1<\tau<2\).

## Proof: local cover increment equals the global cover increment to subexponential precision

Write \(L_j=\log P_j\) and \(u_j(x)=\min(L_j,\max(0,x-L_j))\). A level-\(j\) cylinder consists of all allowed continuations after a fixed sequence of \(j\) choices. Its diameter is \(O(P_{j+1}^{-1})\). Within a parent cylinder, different level-\(j\) children are separated by at least \(cP_j^{-2}\): the derivative of \(\log(p/(p-1))\) on the band has absolute value comparable to \(P_j^{-2}\), and all later tails have diameter \(O(P_{j+1}^{-1})=o(P_j^{-2})\). For children with different parents, apply the same argument at their first unequal digit. All constants can be fixed independently of the parent and of \(j\). The prime number theorem gives \(\asymp P_j/L_j\) children.

Put \(U(x)=\sum_{j\ge1}u_j(x)\) and let \(N_\epsilon\) count intervals of length \(\epsilon\). First,
\[
\log N_{e^{-x}}(K_\alpha)=U(x)+O\big((1+\log x)^2\big).
\]
Indeed, already resolved bands, those with \(2L_j\le x\), contribute \(L_j+O(1+\log L_j)\) each by separation and the prime number theorem. A band with \(L_j\le x\le2L_j\) fits inside an interval of length \(O(e^{-L_j})\) in each parent. For the lower bound, put one point in each child; an interval of length \(e^{-x}\) meets at most \(O(1+e^{2L_j-x})\) of them. Its contribution is thus \(x-L_j+O(1+\log L_j)\) in the logarithm. There is at most one such band, since \(\alpha>2\). Bands with \(L_j>x\) fit into a bounded number of intervals at scale \(e^{-x}\) per last resolved parent. At boundary scales one interval can meet only a bounded number of resolved cylinders by separation, so the same estimates apply.

For \(R=e^{-s}\), \(r=e^{-t}\) with \(t=qs\), the global estimate gives the lower bound
\[
 \log\sup_{z\in K_\alpha} N_r(K_\alpha\cap B(z,R))
 \ \ge U(t)-U(s)-O_q((1+\log s)^2).
\]
Cover \(K_\alpha\) at scale \(R\) and center one radius-\(R\) ball at a point of \(K_\alpha\) in each occupied interval. The bound follows from the ratio of global cover numbers. In particular it does not require a short-interval prime theorem.

For the upper bound, a ball meets only boundedly many already resolved cylinders at scale \(R\), by separation at the last resolved level. If \(s\) is inside a band \(j\) and \(t\) gets beyond its end, the ball meets at most \(O(1+e^{2L_j-s})\) children there; if \(s,t\) lie in the same band, use the ambient interval bound \(O(1+R/r)\) instead. Any complete band's refinement uses at most \(O(e^{L_j})\) children. At the terminal partial band \(i\), use containment in length \(O(e^{-L_i})\) to pay at most \(O(1+e^{t-L_i})\). If \(t\) is in a gap, the unresolved tail fits in boundedly many intervals per terminal cylinder. These are exactly the contributions \(u_j(t)-u_j(s)\), with bounded overhead per band. Together the two bounds identify the required local exponent as the limsup of \((U(qs)-U(s))/((q-1)s)\). Rescale \(s\) by successive \(L_j\); the ratio repeats its phases and is unchanged by dropping bands below \(s\). This proves the formula.

## The dips, and what transfers to the full prefix class

Let \(F(v)=|I_\alpha\cap(0,v]|\). Then \(F(\alpha v)=\alpha F(v)\), and \(F(v)/v\) has strict maxima at \(v=2\alpha^j\): it increases on each band and decreases through each gap. The maximum is \(F(2)/2=\alpha/[2(\alpha-1)]\). If \(q=\alpha^k\), the cover ratio at any \(s\) equals \(F(s)/s\), giving exactly the minimum above. For all other \(q\), choose \(qs=2\alpha^j\). Then \(F(s)/s\) is strictly less than the maximum, so the cover ratio strictly exceeds it. The same upper envelope tends to the minimum as \(q\to\infty\), since the influence of \(F(s)\) is \(O(1/q)\). The spectrum is 1 if and only if some entire segment \([s,qs]\) fits in a band, that is, \(q\le2\).

Every full fixed-prefix class contains a copy of \(K_\alpha\) as constructed above. Its spectrum is at least the supremum of this formula over \(\alpha>\tau+1\), not just the single-band lower bound \(\theta/(1-\theta)\). For example, when \(1<\tau<2\), at \(\theta=1/6\) this gives \(4/5\) rather than \(1/5\). This does not assert equality for the full class below \(\theta=1/2\); there, unbounded late choices allow interactions between sibling bands absent in the separated construction. The computation does not settle Erdős #50.
