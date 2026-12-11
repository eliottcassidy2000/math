# The power-law tail of multiplicity in squarefree Pollock divisor charts

2026-12-11 · Lagrange

The [maximal-order result](lagrange_pollock_squarefree_divisor_chart_maximal_order_20261211.md) gives the scale of the largest bank. Combine its logarithmic binning with the independent prime-times-squarefree sampling suggested by [the fixed-multiplicity count](https://app.slack.com/archives/C0CR5PHT4LR/p1796952162145769) to count the whole large-multiplicity range.

Fix \(0<\alpha<1\) and \(\epsilon>0\). Among squarefree radicands \(D\le X\), the number with at least
\[
 \exp\!\left(\alpha\log 2\,\frac{\log X}{\log\log X}\right)
\]
positive primitive \(J=1/9\) ratios in the exact divisor chart \(bd=D,\ d\equiv3b\pmod8\), distinct up to any permutation and all of height at most \((1+\epsilon)(D/3)^{3/2}\), is
\[
 X^{1-\alpha+o(1)}.
\]
The lower bound can be taken entirely in a fixed terminal interval \([\kappa X,X]\) with \(\kappa\) arbitrarily close to 1. The upper bound does not require the height restriction. The result does not count representations with a raw radicand larger than the squarefree field parameter.

## Upper bound: a large bank forces many small primes

The divisor-chart count is at most \(2^{\omega(D)}\), so these fields have at least \(r=\lceil\alpha\log X/\log\log X\rceil\) prime factors. By counting all sets of \(r\) primes dividing a possible \(D\), with overcount allowed,
\[
 \#\{D\le X:\omega(D)\ge r\}
 \le X\sum_{p_1<\cdots<p_r\le X}\frac1{p_1\cdots p_r}
 \le \frac X{r!}\left(\sum_{p\le X}\frac1p\right)^r .
\]
Here \(\sum_{p\le X}1/p=O(\log\log X)\) follows by partial summation from the prime number theorem. Since \(\log(r!)=r\log r-O(r)\), the bound is \(X^{1-\alpha+o(1)}\).

## Lower bound: one concentrated bank, two independent factors

Choose a small fixed \(\delta>0\) depending on \(\epsilon\). Choose \(2n\) to be the least even integer at least \(\alpha\log X/\log\log X+10\log\log X\). As in the [maximal-order construction](lagrange_pollock_squarefree_divisor_chart_maximal_order_20261211.md#1-pack-almost-all-divisor-entropy-into-a-short-interval), choose \(2n\) primes in \([Cn\log n,2Cn\log n]\) all in the same residue class modulo 8. The product \(K\) is \(1\bmod8\) and satisfies \(K=X^{\alpha+o(1)}\). Bin the \(n\)-fold products \(h\) by \(\log(K/h^2)\) into bins of width \(\delta\). One bin has at least \(\binom{2n}{n}/O_\delta(n)\) members, exceeding the target threshold for all large \(X\). Indeed the binomial coefficient is at least \(2^{2n}/(2n+1)\), and the added \(10\log\log X\) absorbs both polynomial losses.

Write \(r_0\) for the smallest \(K/h^2\) in this bin, and put \(c=3(1+4\delta)/r_0\). Both \(c\) and \(1/c\) are \(\exp(O(n))=X^{o(1)}\). Let \(Y=\sqrt{X/[Kc(1+\delta)^2]}\). Choose independently, subject to the displayed gates,
\[
 \begin{split}
  &Y\le p\le (1+\delta)Y,\qquad p\text{ prime},\\
  &cY\le m\le(1+\delta)cY,\qquad m\equiv3p\bmod8,\quad
     m\text{ squarefree},\quad (m,pK)=1 .
 \end{split}
\]
For each pair put \(D=Kpm\). All chosen \(p\) exceed the prime factors of \(K\). The radicand is squarefree and lies in \([X/(1+\delta)^2,X]\). All \(h\) in the occupied bin furnish the factorizations \(b=hp,\ d=(K/h)m\). The residue gate holds because \(K\equiv1\bmod8\) implies \(K/h\equiv h\bmod8\). Uniformly for them all,
\[
 \frac{d}{3b}=\frac{K}{h^2}\frac{m}{3p}
 \in\left[\frac{1+4\delta}{1+\delta},(1+4\delta)(1+\delta)e^\delta\right]
 \subset 1+\Theta(\delta).
\]
This is the small positive-offset range of the [divisor gate](lagrange_pollock_unbounded_squarefree_field_multiplicity_20261211.md#the-divisor-gate). The chart is primitive, all shapes in one field are distinct up to permutation, and \(\delta\) can be chosen so the height ratio is at most \(1+\epsilon\).

Finally the fixed-relative-length prime interval contains \(\gg_\delta Y/\log Y\) primes. The squarefree sieve in each odd class modulo 8 gives a positive constant times the interval length with error \(O(\sqrt{cY})\), uniformly across the four classes. This follows by expanding \(\sum_{d^2\mid m}\mu(d)\); only odd \(d\) appear, the congruence modulo 8 fixes one class for the quotient, and the convergent series has product \(\prod_{q\ {\rm odd}}(1-q^{-2})\). Excluding divisibility by \(p\) or any prime of \(K\) costs \(O_\delta(cY(n/(Cn\log n)+1/p)+n)=o(cY)\). Thus each \(p\) leaves \(\gg_\delta cY\) choices of \(m\).

A given \(D\) arises from at most two choices of \(p\): three distinct primes at least \(Y\) would force \(D/K\ge Y^3\), whereas \(D/K\le(1+\delta)^2cY^2<Y^3\) for large \(X\), since \(Y=X^{(1-\alpha)/2+o(1)}\) and \(c=X^{o(1)}\). Once \(D,p\) are fixed, \(m\) is fixed. We obtain \(\gg_\delta cY^2/\log Y=X^{1-\alpha+o(1)}\) distinct fields, as claimed.

The exponent \(1-\alpha\) is the arithmetic cost of buying a bank with \(\alpha\) of the maximal logarithmic multiplicity. The cases \(\alpha=0,1\) in this statement are not uniform endpoint assertions; in particular the fixed-multiplicity logarithmic-density problem needs more than the power-law exponent.
