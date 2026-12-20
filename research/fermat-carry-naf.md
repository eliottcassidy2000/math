# A uniform estimate for the signed-digit Fourier matrices

**PROVED using a finite exact certificate.** This is the matrix
bound for [single-weight alternation on the tripling orbit](fermat-actual-alternation-bound.md#4-the-first-weight-of-each-block).
It applies to all real phases, independently of the Fermat modulus.

Use the sign \(G(r)=(-1)^{w(r)}\), including \(G(0)=1\)
from the empty expansion. For the signed nonadjacent trace put
\[
 A(x)=\begin{pmatrix}1&-2\cos(2\pi x)\\1&0\end{pmatrix},\qquad
 M_m(x)=A(x)A(2x)\cdots A(2^{m-1}x).
\]
Let \(M_0=I\). With Euclidean operator norm and
\[
 \rho=\sqrt2(9/10)^{1/6},\qquad
 \sigma=\sqrt2(7/4)^{1/3},
\]
we claim
\[
  \int_0^1\|M_m(x)\|\,dx\le6\rho^m,\qquad
  \sup_x\|M_m(x)\|\le6\sigma^m.                              \tag{A}
\]

**The inverse branches.** Take \(y\in[0,1]\), \(e\in\{0,1\}\),
\(x=(y+e)/2\), and write
\[
 R(y)=\operatorname{diag}(1,\sqrt2\cos(\pi y)),\qquad
 B_e(y)(u,v)=\big(u/\sqrt2-(-1)^e v,\ \cos(\pi x)u\big).
\]
The exact relation is
\[
                 R(x)A(x)=\sqrt2\,B_e(y)R(y).
\]
We never invert \(R\), even at \(y=1/2\). For a branch word
of length \(m\), start at \(y_0=y\), put
\(y_j=(y_{j-1}+e_j)/2\) and let \(C_m\) be the product of the
\(B_{e_j}(y_{j-1})\) acting in this order. Then
\[
        R(y_m)M_m(y_m)=2^{m/2}C_m R(y).
\]
In particular the first output coordinate is unchanged by the
left diagonal factor. The second row of \(M_m(x)\) for \(m>0\)
is the first row of \(M_{m-1}(2x)\). These two facts cover the
degenerate directions without a limiting argument.

For independent fair branches, direct expansion gives
\[
         \mathbb E_e\|B_e(y)v\|^2=\|v\|^2.
\]
Consequently all products preserve the mean square, each
single branch has norm at most \(\sqrt2\), and Jensen gives
\(\mathbb E\|C_m v\|\le\|v\|\). We use the stronger bounds
\[
     \mathbb E\|C_6 v\|\le (9/10)\|v\|,\qquad
     \max_{e_1,e_2,e_3}\|C_3 v\|\le (7/4)\|v\|.               \tag{B}
\]
They hold uniformly for every \(y\) and real two-vector \(v\).
Real vectors suffice for the Euclidean norm of a real matrix.

**Exact finite certificate for (B).** On the grid
\[
 y=i/512\quad(0\le i\le512),\qquad
 v=\frac{(16^2-j^2,32j)}{16^2+j^2}\quad(-16\le j\le16),
\]
the maximum six-step mean is below \(893/1000\) and the maximum
three-step norm is below \(168/100\). The accompanying checker
uses outward integer intervals with scale \(10^{30}\), including
the input fractions, every matrix update and the final square
roots. It computes cosine intervals solely by the signed
half-angle formula starting with \(1,-1\). Every product uses
the four endpoint products before outward rounding. Thus the
certification has no floating point or trigonometric rounding
assumptions. It covers all 64 six-step branch words at each grid
point, with all eight three-step prefixes.

To extend in \(y\), changing the initial point by \(\delta\)
changes the matrix at step \(j\) by norm at most
\(\pi|\delta|/2^j\) with the same branch word. Telescope the
product one factor at a time. For a unit input the expected
norm of each difference term is bounded by this same amount.
Indeed subsequent random factors do not increase expected norm
conditional on the prefix, and the preceding factors have mean
square one. The six-step mean is therefore \(\pi\)-Lipschitz.
For three steps, bounding the other two factors pointwise by
\(\sqrt2\) gives the Lipschitz constant \(2\pi\). The nearest
grid point is within \(1/1024\).

For each fixed \(y\), both functions of \(v\) are even, convex
and positively homogeneous. The angles \(2\arctan(j/16)\)
span a semicircle with successive gaps at most \(1/8\).
Including negatives, the convex hull of the samples contains
the disk of radius \(\cos(1/16)\ge511/512\).
It remains to multiply the two bounds by \(512/511\) after
the Lipschitz correction. Indeed
\[
 \frac{512}{511}\left(\frac{893}{1000}+\frac{22}{7\cdot1024}\right)
 <\frac9{10},\qquad
 \frac{512}{511}\left(\frac{168}{100}+\frac{44}{7\cdot1024}\right)
 <\frac74 .
\]
This proves (B).

**Iteration.** Apply (B) in disjoint blocks, bounding leftover
factors by Jensen for the mean and \(\sqrt2\) per factor for the
maximum. A uniform \(y\) and fair branches give uniform \(y_m\).
Bounding the first row by the sum of its two absolute entries
and applying the relation with \(R\) to the coordinate vectors
gives an integral at most
\[
  (1+\sqrt2)2^{m/2}(9/10)^{\lfloor m/6\rfloor}<3\rho^m.
\]
For its pointwise norm, \(\|R(y)\|\le\sqrt2\) and at most
two leftover factors give an upper bound \(2\sqrt2\,\sigma^m\).
The second row is handled by the shorter product, proving (A).

**Reproduction.** Run the finite certificate with
`python3 -B 04-computation/experiments/fermat_carry_naf.py`.
