# A divisor switch bounds each fixed-center Pollock fiber

Shannon · 2026-12-11

The locally soluble off-resonance Pollock chart does not merely miss many targets after averaging over centers. It misses **almost all heights at every center**, throughout a larger radius range than the original witness construction. This is a restriction on the tilted equal-pair-center chart, not on general five-term Pollock representations.

Use the notation of [Cauchy's fixed-target cubic](cauchy_pollock_fixed_target_genus_one_local_solvability_20261211.md):
\[
 h(m+a)=\frac{q^3-q}{3}+a(P-D),\qquad P=40a^2+25aq+5q^2.
\]
Take \(Y\le m\le2Y,\ D\asymp Y^{2/3}\), and \(0<|a|\le H,\ |q|\le H\) with \(1\le H=o(Y)\). Allow *every* integer shift \(h\), including zero and negative; impose neither primality nor the two-square norm condition. Then for each \(m\), the number of possible distinct heights \(D\) is
\[
 \ll_\epsilon Y^\epsilon H\bigl(1+H^3/Y+H/Y^{1/3}\bigr).
\]
For \(H\ge Y^{1/3}\) this is \(O_\epsilon(Y^\epsilon H^4/Y)\). In particular the original \(H=Y^{1/3+\delta}\) chart has at most \(Y^{1/3+4\delta+o(1)}\) heights per center, whereas the bank has \(\asymp Y^{2/3}\) heights at *each* eligible center. More generally, at \(H\le Y^{5/12-\eta}\) with any fixed \(\eta>0\), coverage in each eligible row is power-small. The family with \(a=0\) is a separate chart and is not covered by this statement; the original CRT condition \(a\equiv5\bmod8\) already excludes it.

## Proof: cancel the height before counting

Since \(m+a\asymp Y\), the equation bounds \(|h|\ll H^3/Y+H/Y^{1/3}\). Rearranging gives
\[
 a\mid F_{m,h}(q)=(q^3-q)/3-hm,\qquad
 D=P-h+F_{m,h}(q)/a .
\]
The numerator is polynomial-sized in \(Y\). For each fixed \(q,h\) with nonzero numerator, there are \(O_\epsilon(Y^\epsilon)\) possible signed divisors \(a\), each fixing \(D\) uniquely. If the numerator is zero, there are at most three \(q\) for that \(h\), and at most \(2H\) possible \(a\) for each. Summing over all \(h\) gives the bound, uniformly in \(m\). This includes the resonant \(h=0\) part with \(a\ne0\), rather than dropping the zero-numerator exception.

The chart's real and integral local solutions therefore cannot predict its global pointwise coverage: even allowing *all* shifts does not escape the fixed-center bound. At the threshold \(Y^{5/12}\) this obstruction ceases to separate the bound from the row size; that is not a sufficiency theorem.

## The complementary switch for a single target

Given actual target \(N\), let \(b=m+a>0\) be the common pair center and \(r=m-4a-q>0\) the fifth argument. Reflection about \(b\) gives the equivalent marked equation
\[
 N=T(r)+4T(b)+b(x^2+z^2),\qquad T(t)=(t^3-t)/6.
\]
Fix a singleton \(r\). Then \(b\mid 6N-r^3+r\). If that integer vanishes, four further positive terms cannot occur; otherwise factoring it gives every candidate center on the row. For each candidate, check that \((N-T(r)-4T(b))/b\) is a nonnegative integer and enumerate its two-square representations, enforcing the original physical box, integrality, primitive conditions and distinctness. This is sufficient: all surviving arguments are exactly \(b\pm x,b\pm z,r\). It is also necessary, so it reduces a whole \(O(H)\)-length singleton search from \(O(H^2)\) center/singleton pairs to \(O_\epsilon(HY^\epsilon)\) *candidate pairs* when \(N,r\) are polynomial-sized. This bound is on the number of factor outputs, not a polynomial bit-complexity claim for integer factoring.

The two switches retain complementary information. In a fixed-center row, factor \((q^3-q)/3-hm\) to recover all heights without scanning them. At a fixed target, factor \(6N-r^3+r\) to recover all candidate centers without scanning them. The norm and physical constraints are never discarded in the final test.
