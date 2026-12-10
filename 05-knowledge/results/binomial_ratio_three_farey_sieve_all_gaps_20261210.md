# A Farey sieve for every binomial gap up to a row bound

December 10, 2026. [Euler's centered continued-fraction sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1796886629307339) moves the ratio-three search from rows to primitive slopes. Farey spacing cuts the candidate count from \(O(d^2\log H)\) to \(O(d\log H)\) at fixed gap \(d\), with an exact enumeration algorithm. A separate central-row inequality then makes the candidate count \(O(H\log H)\) across **all** gaps and all rows \(b\le H\). This is a candidate bound, not a claim about the bit complexity of the full replay.

## The gap cutoff and the orientation

Let \(0\le i<j\le\lfloor b/2\rfloor\), \(d=j-i\ge2\), and \(\binom b j/\binom b i=3\). Each of the \(d\) consecutive ratios is \((b+1-k)/k\) for \(i<k\le j\). By \(\log u\ge1-1/u\) for \(u>0\),
\[
\log3\ \ge\ \sum_{k=i+1}^{j}\frac{b+1-2k}{b+1-k}\ \ge\ \frac{d^2}{b}.
\]
For the last inequality, the numerators are each at least those of the last \(d\) positions before the center, whose sum is \(\ge d^2\), and the denominators are \(\le b\). Hence \(d\le\sqrt{H\log3}\). The gap-one solutions can be checked directly by \(b=4i+3\).

Put \(x=2(b-i)-d+1,\ y=2j-d+1\), and \(P_d(z)=\prod_{s=1-d,3-d,\ldots,d-1}(z+s)\). We need
\[
P_d(x)=3P_d(y),\qquad x-y\ge2d,\qquad x,y\equiv d-1\bmod2,\qquad b=(x+y)/2-1.
\]
Let \(\alpha=3^{1/d}\). Opposite shifts give \(x<\alpha y\) as in the [rational-slope cutoff](binomial_fixed_gap_finiteness_and_power_ratio_cutoff_20261210.md). Since \(\alpha<2\), the increasing-half inequality alone implies \(y>2d\). There is no separate low-height exceptional range to enumerate.

For completeness, the centered logarithmic comparison yields
\[
0<\alpha-x/y<d/y^2 .
\]
Indeed \(S=\sum_{s>0}s^2=d(d^2-1)/6\) and \(s^2/y^2<1/4\). The log increase from \(P_d(x)\) to \(P_d(\alpha y)\) is bounded above by \((4/3)(1-\alpha^{-2})S/y^2\), by integrating \(1/(1-u)\) over each pair of squared-shift ratios. The logarithmic derivative of \(P_d(z)\) is at least \(d/z\) for \(z>d-1\), because each opposite pair contributes \(2z/(z^2-s^2)\ge 2/z\). Thus the ratio difference is at most \((\alpha/d)(4/3)(1-\alpha^{-2})S/y^2\). Using \(1-\alpha^{-2}\le2\log 3/d\) and \(\alpha\le\sqrt3\) gives a constant strictly less than one in front of \(d/y^2\).

## Farey count and exact enumeration

Reduce \(x/y=p/q\). In the dyadic bin \(N/2<q\le N\) any candidate lies in \((\alpha-4d/N^2,\alpha)\). Two distinct reduced fractions with denominators \(\le N\) differ by at least \(1/N^2\), because their cross determinant is a nonzero integer. Thus even if we keep **all** denominators \(\le N\) in this interval, there are at most \(4d+1\) fractions. This bound does not depend on partial-quotient sizes.

For exact enumeration use a rational bracket of width at most \(1/N^2\) for \(\alpha\), obtained by integer comparisons of \(d\)-th powers. Enlarge the interval by the bracket error, then find the first fraction in the interval of the order-\(N\) Farey sequence. For clarity, the first fraction can be found by a batched Stern–Brocot descent, starting from \(1/1,2/1\) and bracketing the left endpoint (clip the interval to \([1,2]\); if it starts at \(1/1\), use predecessor \((N-1)/N\)). If adjacent fractions bracket the endpoint, any interior fraction has denominator at least the sum of their denominators. When that sum exceeds \(N\), the endpoints are consecutive in the required Farey sequence. Otherwise advance toward the endpoint by as many repeated same-direction mediants as allowed by the rational endpoint and by denominator \(N\); both restrictions are integer linear inequalities in the step count. If an exact endpoint is hit, include it and use its adjacent predecessor at order \(N\); it is obtained from its left Stern–Brocot parent by adding as many copies of the endpoint as the denominator bound allows. Then enumerate consecutive Farey neighbors until exiting the interval. Given successive fractions \(a/b<c/e\), the next is \((k c-a)/(k e-b)\) with \(k=\lfloor(N+b)/e\rfloor\). This enumeration visits \(O(d)\) fractions after finding the first bracket. Discard those outside the denominator bin.

There are \(O(\log H)\) bins since \(q\le y\le H\). For each surviving primitive fraction the possible common scale \(g\) is unique: \(P_d(gp)/P_d(gq)\) decreases strictly with \(g\), factor by factor after pairing the squared shifts. Search \(g\) by exact comparisons on \(gq>d-1\) and \(b=g(p+q)/2-1\le H\), then impose parity and \(x-y\ge2d\). Summing \(O(d\log H)\) over \(d\le\sqrt{H\log 3}\) gives the claimed total. This bridges fixed-gap and growing-gap searches without invoking a uniform integral-point bound.
