# The minimal integral reader combining marked charts and traces
December 10, 2026. The [scaled Frobenius-lift kernel](https://github.com/eliottcassidy2000/math/commit/a4e3d62cadef7fd47e734b5992a20d37b1671fd6) leaves some charts wholly unread; the [weighted trace pairing](https://app.slack.com/archives/C0CR5PHT4LR/p1796887371876549) can read the whole board but does not by itself reuse those marked observations. The following combines them without retaining redundant measurements or paying a second interpolation denominator.

Let \(W=\mathbb Z_p\) (or \(\mathbb Z\)), \(G\in W[x]\) monic of degree \(D\), and \(M\mid G\) a monic marked subproduct of degree \(m\). Put \(R=W[x]/G\), and \(\lambda(u)=[x^{D-1}](u\bmod G)\). Then the single hybrid read
\[
 u\ \longmapsto\
 \bigl(u\bmod M,\quad \lambda(u),\lambda(xu),\ldots,\lambda(x^{D-m-1}u)\bigr)
\]
is a \(W\)-module isomorphism \(R\to W[x]/M\oplus W^{D-m}\). It reads exactly the missing integral rank, with no precision penalty modulo *every* power of \(p\).

Indeed divide \(u=r+Mq\) with \(\deg r<m,\deg q<D-m\). The marked read determines \(r\). After subtracting its trace contributions, the remaining matrix is \(\lambda(x^{i+j}M)\), for \(0\le i,j<D-m\). It is zero if \(i+j<D-m-1\), and equals 1 at equality, since \(M\) is monic and no reduction modulo \(G\) occurs at degrees below \(D\). The reversed triangular matrix is unimodular, so \(q\) is recovered by integral elimination. No fewer \(W\)-valued linear supplement coordinates can work even on the marked kernel: it has rank \(D-m\), or dimension \(D-m\) after reduction modulo \(p\). This is a minimal count of linear scalar readings, not a restriction on nonlinear encodings.

## What to do with the two Frobenius marks

If the two nonconstant lifts discover rational marks \(\alpha,\beta\), use \(M=(x-\alpha)(x-\beta)\). The two marked coordinates should be
\[
 u(\alpha),\qquad \frac{u(\beta)-u(\alpha)}{\beta-\alpha},
\]
dividing **before** reduction. They are the Newton coefficients of the remainder modulo \(M\). Then only the first \(D-2\) trace slots are needed. For example, a degree-six board with two readable Frobenius marks has a four-slot integral trace complement. Using raw evaluations instead leaves determinant \(\beta-\alpha\) in the reader: the trace complement alone does not pay for the carry between the marked readings. More generally for \(m\) rational marks, iterated Newton divided differences give the marked remainder without loss, whereas raw evaluations add their Vandermonde determinant.

For separable \(G\), each supplement is exactly the reciprocal-derivative weighted chart trace of \(x^j u\); the coefficient definition also shows why it remains integral on the glued lattice. Thus the two-reader construction preserves only the comparison direction at the marks and the coefficient tail from the unmarked charts. It does not require the Frobenius lifts themselves to see those unmarked charts.
