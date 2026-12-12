# Short signed multiplier powers destroy all ternary trace flags in prime-degree towers

2026-12-12. [Hadamard's inversion test](https://app.slack.com/archives/C0CR5PHT4LR/p1797039280744929) sends every affine-line triple away from zero to a nonline. A bounded degree argument extends this to a whole lane of exponent maps, and measures precisely which subfields can carry exceptions.

Let \(K=\mathbb F_{q^n}\) with \(n\ge2\), and \(m\) a unit modulo \(q^n-1\). Multiplying \(m\) by a power of the characteristic does not change the ternary high-hit test (it postcomposes with a semilinear map). Suppose after doing so that \(m\) is represented by \(a>0\) or by \(-a<0\). In the positive case exclude powers of the characteristic, and put \(D=a\). In the negative case put \(D=2a\).

If a ternary affine-line flag with two linearly independent labels survives under \(x\mapsto x^m\), its normalized ratio \(z\) lies in a proper degree range:
\[
  2\le [\mathbb F_q(z):\mathbb F_q]\le D.
\]
Therefore if the smallest prime divisor of \(n\) exceeds \(D\), the map destroys **every** such line flag. After fixing the first label to 1 there are exactly \((q^n-q)(q-2)\) high flags, so the entire normalized binary flag table differs at exactly twice that many entries. This is a statement about ternary joint trace hits, not about the pair table.

## Exact polynomial test

Write the other labels as \(z\notin\mathbb F_q\) and \(1-t+tz\), \(t\in\mathbb F_q\setminus\{0,1\}\). Surviving collinearity implies some \(u\in\mathbb F_q\setminus\{0,1\}\) gives, in the positive case,
\[
 (1-t+tz)^a=1-u+u z^a.
\]
This is an equation of degree at most \(a\), not an identity: if it were an identity then the two nonzero affine coefficients and the base-\(p\) expansion of \((1+X)^a\) would force \(a\) to be a characteristic power. For a negative representative, clear the two nonzero denominators to get
\[
 z^a=(1-t+tz)^a\bigl((1-u)z^a+u\bigr).
\]
The right side has nonzero degree-\(2a\) coefficient, so this too gives a nonzero polynomial of the asserted degree. In either case a root lies in a subfield of degree dividing \(n\) and at most \(D\), with degree at least two because of independence. The count of potentially surviving flags for each \(t\) is bounded by the smaller of
\[
 (q-2)D \quad\hbox{and}\quad
 \sum_{\substack{d\mid n\\2\le d\le D}}(q^d-q).
\]

For inversion, \(a=1\): the polynomial has degree two and a known root \(z=1\) in the base field, so both roots are in the base field. That recovers the stronger all-dimensions inversion test. For a general short power the low-degree proper subfields are the only possible locations of exceptions; the whole prime-degree tower beyond the degree budget is maximally separated by the three-read flag.
