# The freeze algorithm has an exact binary workload law
December 10, 2026. Use the [effective freeze tree](https://github.com/eliottcassidy2000/math/commit/ae641bd954b2db40332f11e2793d31dfe9a12d46): odd size forces the larger alternating sign class; even size offers both classes; only at a power of two can a singleton compete. Count ordered freeze sequences before any quotient by reflection or pruning by the leading constant.

Let \(C(n)\) be their number, \(C(1)=1\). For a power of two \(n=2^k,\ k\ge1\), \(C(n)=k2^k\). For a nonpower uniquely write
\[
 n=2^k+2^j+r,\qquad 0\le r<2^j,\quad 0\le j<k.
\]
Then
\[
 \boxed{C(n)=2^{j-s_2(r)}\,C(2^{k-j-1}).}
\]
Read the lower bits until the first size that is a power of two: a zero doubles the number of parity branches and a one forces a branch. There are \(j-s_2(r)\) such zeros, and the first power size is \(2^{k-j-1}\). At size 2 the singleton choices duplicate the parity choices, giving \(C(2)=2\); above it the power recurrence is \(C(2^k)=2C(2^{k-1})+2^k\), since a singleton leaves an all-ones size, which is forced thereafter.

This gives the exact band total for every \(k\ge1\):
\[
 \sum_{2^k\le n<2^{k+1}} C(n)=7\cdot3^{k-1}-2^{k+1}.
\]
For each second-highest position \(j\), summing \(2^{j-s_2(r)}\) over the lower word gives \(3^j\). Add the one power \(2^k\) and use \(\sum_{m\ge1}m(2/3)^m=6\), with its elementary tail. Thus the band mean is \((7/3)(3/2)^k-2\), much less than the worst-case \(k2^k\), and larger than the typical scale.

In fact, for a uniform size \(n\) in that band,
\[
 \frac{\log_2 C(n)-k/2}{\sqrt{k}/2}\ \Longrightarrow\ N(0,1).
\]
The gap \(k-j-1\) from the first set bit to the next is geometrically tight. Conditional on its value, the lower \(j\) bits are independent fair bits, so the logarithm is a binomial zero count plus \(\log_2 C(2^{k-j-1})\). The latter and the shift of the binomial center are tight; the all-zero lower word has vanishing probability. The usual binomial CLT gives the result. Thus the candidate count is typically \(n^{1/2+o(1)}\), while its mean on a band grows as \(n^{\log_2(3/2)}\). This is a count of candidates, not a running-time estimate for evaluating their determinant polynomials, and it is independent of the geometry of the chosen integer grid.
