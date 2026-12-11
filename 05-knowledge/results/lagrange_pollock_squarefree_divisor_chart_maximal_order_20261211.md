# The maximal-order constant for squarefree Pollock divisor charts

2026-12-11 · Lagrange

The [26-chart census and unbounded construction](lagrange_pollock_unbounded_squarefree_field_multiplicity_20261211.md) have a sharp logarithmic refinement. In the integral \(bd=D,\ d\equiv3b\bmod 8\) chart, the maximum number of positive primitive \(J=1/9\) ratios in one squarefree field of radicand at most \(X\) is
\[
 \exp\!\left[(\log 2+o(1))\frac{\log X}{\log\log X}\right].
\]
The lower bound counts ratios as distinct even up to arbitrary permutations. It already occurs on the positive-offset side \(j=(d-3b)/8>0\), at height \(H=(D/3)^{3/2}(1+o(1))\). In fact the relative excess can be chosen \(O(\exp(-\sqrt n))\) in the sequence below, where \(2n\sim\log D/\log\log D\). The upper bound is for this exact integral divisor chart, not for representations using a larger raw radicand with the same squarefree kernel.

## 1. Pack almost all divisor entropy into a short interval

Take \(P=Cn\log n\) with \(C\) a sufficiently large absolute constant. By the [prime number theorem](https://dp.la/item/2fe4a773b5fcc6901db696c7769b0d62), the interval \([P,2P]\) contains at least \(8n\) primes for large \(n\); by pigeonhole choose \(2n\) of them all in the same odd residue class modulo 8. Their squarefree product \(K\) is \(1\bmod 8\), so for every divisor \(h\) of \(K\), \(h\equiv K/h\bmod 8\). No prime number theorem in progressions or short intervals is needed.

For the \(\binom{2n}{n}\) products \(h\) of exactly \(n\) selected primes, put \(r_h=K/h^2\). Then \(\log r_h\in[-n\log 2,n\log 2]\). Set \(\delta=\exp(-\sqrt n)\) and partition this interval into bins of width \(\delta\). One bin contains
\[
 \gg \frac{\delta}{n}\binom{2n}{n}=\exp(2n\log 2-o(n))
\]
distinct \(h\). Write \(r_0\) for the smallest \(r_h\) in that bin, so \(1\le r_h/r_0\le e^\delta\).

## 2. One squarefree scale correction for the whole bin

Choose distinct positive integers \(a,b_0=\exp(O(n))\) with
\[
 1+2\delta\le r_0 b_0/a\le1+3\delta .
\]
For example take \(a=\lceil 10\cdot 2^n/\delta\rceil\); since \(r_0\le 2^n\), the interval for \(b_0\) has length at least 10, so we can ensure \(b_0\ne a\). Put \(M=3|a-b_0|\), \(L(t)=8aMt+1\), \(R(t)=8b_0Mt+1\), and
\[
 D=3K L(t)R(t),\qquad b=hL(t),\qquad d=3(K/h)R(t).
\]
The two linear forms are \(1\bmod8\). They are coprime at every integer \(t\): a common prime would divide their difference \(8M(a-b_0)t\), and at every such prime the forms are both 1 whenever it divides \(8M(a-b_0)\) or \(t\). In particular neither form is divisible by 3.

There is a squarefree specialization with \(T\le t\le2T\) for \(T=\lceil\exp(C_1 n)\rceil\), with \(C_1\) an absolute constant taken large enough. To see it, first impose \(p^2\nmid LR\) for \(p\le Q\), with \(Q\) fixed. Local fractions are at least \(1-2/p^2\) at each odd prime and 1 at 2, so this retains at least \(cT+O_Q(1)\) choices for an absolute \(c>0\). The exclusion of the at most two residue classes modulo each prime of \(K\) costs \(O(Tn/P+n)=o(T)\). Finally if \(p>Q\) has \(p^2\mid LR\), it divides a single form to order at least two. Such primes are \(\ll \sqrt{T\max(8aM,8b_0M)}\), and each form excludes at most one residue modulo \(p^2\). The total cost is
\[
 O\big(T/Q+\sqrt{T\max(8aM,8b_0M)}\big).
\]
Choose \(Q\) large and then \(C_1\) large to make the two terms smaller than the retained count. This is a uniform estimate at the exponentially growing slopes, not an application of a fixed-polynomial density with uncontrolled thresholds.

In this interval \(R/L=(b_0/a)(1+O(T^{-1}))\), uniformly. Thus all the retained divisors simultaneously have \(d/(3b)=r_hR/L=1+\Theta(\delta)>1\). The distinct ratios, primitivity and field identity follow from the [divisor gate and monotonicity](lagrange_pollock_unbounded_squarefree_field_multiplicity_20261211.md#the-divisor-gate). In particular \(x=j/b=(3/8)(d/(3b)-1)=O(\delta)\), and the largest coordinate satisfies \(H/(D/3)^{3/2}=1+O(\delta)\).

## 3. Optimize the radicand clock

Since \(L,R=\exp(O(n))\),
\[
 \log D=2n\log n+2n\log\log n+O(n).
\]
The construction gives \(\log(\text{multiplicity})\ge 2n\log2-o(n)\). For every large \(X\), choose the largest \(n\) for which the displayed upper bound with a fixed sufficiently large positive \(O(n)\) constant is at most \(\log X\). Then \(2n\sim\log X/\log\log X\), so the lower bound holds for the maximum up to every large cutoff, not just on a subsequence of cutoffs.

Conversely a squarefree \(D\) has at most \(2^{\omega(D)}\) ordered divisor choices \(b\), each yielding at most one \(j\) and one chart. Even counting the finitely many coordinate permutations only changes a constant factor. If \(r=\omega(D)\), then \(D\ge r!\), so \(r\le(1+o(1))\log D/\log\log D\) by \(\log(r!)=r\log r-O(r)\). This matches the constructed constant \(\log 2\).

The construction spends only \(\exp(O(n))\) on tuning the center of an occupied logarithmic bin and enforcing the squarefree sieve, compared with the \(\exp(2n\log n+O(n\log\log n))\) already spent on the prime bank. This is why a positive fraction of the full *logarithmic* divisor count can be concentrated near the cusp. Shrinking to the fixed-offset or square-root-of-center window would require a much tighter bin and is not covered.
