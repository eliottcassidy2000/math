# Rule 30 effective rank from short Rule 90 currents

**PROVED reductions.** A signed cut has large effective rank precisely
when a suitable test of correlations over much shorter time intervals
succeeds, in the asymptotic sense of (3). If all cuts have bounded
effective rank, every limiting shell law must retain a nonzero invariant
correlation between copies sharing the same binary phase. It must also
pay a sharp entropy cost. The required cancellation or high entropy
for the actual single seed remains **OPEN**.

## Physical and wrapped lags

Use the [crossing moment](rule30-crossing-moments.md) convention.
Let \(w=2^k\), \(B=2^{m-1-k}\), \(L=wB\), and write \(f_n=(-1)^{c_n}\)
for the spin of the single-seed center. Set
\[
 A_{ab}=f_{L+a+wb},\qquad
 D=\frac{L^2}{\|AA^\top\|_F^2},\qquad 0\le a<w,\quad 0\le b<B.
\]
At a physical time lag \(0\le j<w\) measure
\[
 U_j=\frac1w\sum_{a=0}^{w-1}
       \left(\frac1B\sum_{b=0}^{B-1} f_{L+a+wb}f_{L+a+wb+j}\right)^2 .
\]
This uses a few dates beyond the shell. For a nonempty set of distinct
shifts \(S\subset[0,w)\) put
\[
 E_S=|S|^{-2}\sum_{u,v\in S}U_{|u-v|},\qquad
 e_S=(w|S|^2)^{-1}\sum_{u,v\in S}|u-v|.
\]
Then
\[
               D^{-1}-e_S\ \le\ E_S\ \le\ \frac{w}{|S|D}+e_S.        \tag{1}
\]
For the proof let \(v_a\) be row \(a\) divided by \(\sqrt B\), and
\(P_a=v_av_a^\top\) using column notation for the vector. Replace
\(U_j\) by \(Q_j=w^{-1}\sum_a\langle P_a,P_{(a+j)\bmod w}\rangle_F\).
These squared row correlations differ on at most \(j\) low indices,
so \(|U_j-Q_j|\le j/w\). Now
\[
 D^{-1}=\left\|\frac1w\sum_aP_a\right\|_F^2
       =\frac1w\sum_j Q_j
       \le\frac1w\sum_a\left\|\frac1{|S|}\sum_{u\in S}P_{(a+u)\bmod w}
                         \right\|_F^2.
\]
The last expression is \(E_S\) with wrapped lags. In its expansion
each directed cyclic difference occurs at most \(|S|\) times.
Since all \(Q_j\) are nonnegative, this proves (1).

For \(S=[0,h)\cap\mathbb Z\) abbreviate \(E_S=E_h\). Thus
\[
 E_h=\frac1h+\frac2{h^2}\sum_{j=1}^{h-1}(h-j)U_j,\qquad
 e_S=\frac{h^2-1}{3hw}.                                         \tag{2}
\]
Along any sequence of cuts with \(w\to\infty\),
\[
        D\to\infty\quad\Longleftrightarrow\quad
        \exists h\to\infty,\quad h=o(w),\quad E_h\to0 .            \tag{3}
\]
Indeed take \(h=\lceil w/\sqrt D\rceil\) in the forward direction,
using \(D\le w\). The reverse follows immediately from (1).
For a sufficient test one can also take any sparse set \(S\) with
diameter \(o(w)\), for example growing lists of powers of two.

## What has to cancel inside the shorter interval

Let \(F\) be Rule 30, \((Rx)_i=x_{i-1}\oplus x_{i+1}\) Rule 90, and
\(J(x)_i=x_i(1-x_{i+1})\) the oriented 10 indicator. Then
\(Fx=Rx\oplus J(x)\). This decomposition uses a different linear rule
from [THM-3463, section 3](../01-canon/theorems/THM-3463-rule30-mealy-section-suffix-parity-current-and-complexity-boundary.md),
where the transported events are 11. With \(i\subseteq q\) meaning
a binary submask, put
\[
 W_q(x)=\bigoplus_{i\subseteq q} x_{2i-q},\qquad
 Z_j(x)=(-1)^{x_0\oplus W_j(x)\oplus
               \bigoplus_{r=0}^{j-1}W_{j-1-r}(J(F^r x))}.
\]
Pascal parity gives \(W_q(x)=(R^qx)_0\). Iterating the update therefore
gives \(Z_j(x_n)=f_n f_{n+j}\) for the actual row \(x_n\). Each
\(U_j\) tests the average of this sign over high digits **before**
squaring and averaging over low digits. Only sites \([-j,j]\) of
the starting row are needed. For \(j=2^d\) the free term \(W_j\)
uses just the two endpoints. More generally with shifts \(u,v\)
one can use the two endpoint formulas at powers of two by averaging
\(Z_u Z_v\) at a common starting date. Shifting the starting date
by \(\min(u,v)\) permutes the low phases and changes at most that
many of the \(wB\) summands at the ends. The resulting squared-mean
statistic differs from \(U_{|u-v|}\) by at most \(4\min(u,v)/L\).

## An invariant obstruction for the singleton

Average the pairs \((x_n,n)\) over \(L\le n<2L\), with the second
coordinate in the 2-adic integers, retaining every low binary digit.
Take any weak subsequential limit \(\nu\). The clock \(z\) is uniform
modulo every binary power. The law is invariant under
\((x,z)\mapsto(Fx,z+1)\) by telescoping. No spatial stationarity
is assumed.

Condition two independent rows \(x,y\) on the **same** clock \(z\),
obtaining a law \(\lambda\) of \((x,y,z)\). It is invariant under
\(T(x,y,z)=(Fx,Fy,z+1)\), since advancing the clock is invertible and
the conditional row laws advance accordingly. Put
\(V(x,y,z)=(-1)^{x_0+y_0}\), and let \(P\) be the orthogonal projection
in \(L^2(\lambda)\) onto \(T\)-invariant functions.

For each fixed \(w=2^k\), write \(d_w\) for the limit of \(1/D\) on
the chosen subsequence. This limit exists, since the row products
in its definition use only fixed finite times conditioned on a low
residue. Then
\[
  \limsup_{k\to\infty} d_{2^k}
    \le \|PV\|_2^2
    =\lim_{h\to\infty}\left[\frac1h+
       \frac2{h^2}\sum_{j=1}^{h-1}(h-j)
          \left\|E_\nu[Z_j\mid z]\right\|_2^2\right].            \tag{4}
\]
Indeed, at fixed \(w,j\), \(U_j\) tends to
\(\|E_\nu[Z_j\mid z\bmod w]\|_2^2\), bounded by the same expression
using the full clock. The latter equals
\(\langle V,V\circ T^j\rangle_\lambda\) by conditional independence.
Apply (1) first at fixed \(h\), then let \(k\) grow. The bracket in
(4) is the squared norm of the average of \(V\circ T^s\),
\(0\le s<h\). These averages converge to \(PV\) because they telescope
to zero on differences \(g-g\circ T\), whose closed linear span is
the orthogonal complement of the fixed functions. For the last fact
the composition operator is an isometry, whose adjoint has the same
fixed vectors by equality in Cauchy–Schwarz.

Consequently a bound \(D\le C\) on every cut of the chosen shells
forces \(\|PV\|_2^2\ge1/C\). Conversely one shell limit with
\(PV=0\) suffices for unbounded effective rank. If **every** shell
limit has this property, then \(\max_k D_{m,k}\to\infty\) by
compactness, since a bounded subsequence of maxima would contradict
(4). This gives the balance consequence of the crossing moment note.

It matters that copies share the clock. For the abstract sign word
\(f_n=(-1)^{\mathrm{popcount}(n)}\) every cut factors into two signs,
so \(D=1\). Yet its ordinary lag correlations \(a_j\) have vanishing
Cesàro mean square. In fact averaging even and odd positions gives
\(a_0=1\), \(a_{2j}=a_j\), \(a_{2j+1}=-(a_j+a_{j+1})/2\).
The limits on binary shells exist by the contraction for \(a_1\)
and induction for larger lags. If \(x=a_j,y=a_{j+1}\), the four
values starting at \(4j\) are \(x,(y-x)/4,-(x+y)/2,(x-y)/4\).
Their squared sum is at most \(3(x^2+y^2)/2\). Hence the sum of
squares over \([0,4^n)\) is \(O(3^n)\), including the single extra
endpoint in each recursion. Ordinary unconditioned correlations
would incorrectly accept this rank-one example.

## A sharp entropy cost

Let \(h_*\) be the temporal entropy rate in bits of the center under
\(\nu\). If every cut on the chosen shells has \(D\le C\), then
\[
               h_*\le H_2\left(\frac{1+C^{-1/4}}2\right),         \tag{5}
\]
where \(H_2\) is binary entropy. This also holds if
\(\limsup_{k\to\infty}d_{2^k}\ge1/C\). In particular entropy one
for even one such law forces unbounded rank.

For a fixed \(w\) let \(Y\) be the length-\(w\) spin word under
\(\nu\) conditional on clock zero modulo \(w\). Then
\(H(Y)\ge wh_*\). Indeed condition a long word on its starting
phase and split into aligned blocks, with at most two partial blocks.
Each full block has the law of \(Y\), and the endpoints and phase
cost at most \(2w+\log_2 w\) bits in total. Divide by length and let
it tend to infinity.

The decreasing eigenvalues of \(E[YY^\top]/w\) sum to one and their
squares sum to \(d_w\). The first \(r\) have sum at least
\(\sqrt{(d_w-1/r)_+}\), since the remaining square sum is at most
\(1/r\). Record the first \(r\) orthonormal projection coordinates
of \(Y\) rounded to nearest integers, costing \(O(r\log w)\) bits
denoted by \(K\). Conditional means minimize squared error, so
\[
 \frac1w E\|E[Y\mid K]\|^2\ge
         \sqrt{(d_w-1/r)_+}-r/(4w).
\]
Indeed one can reconstruct the recorded projection with squared error
at most \(r/4\), orthogonally to the discarded part. Binary entropy
as a function of the squared mean, \(b(t)=H_2((1+\sqrt t)/2)\),
is decreasing and concave. This follows from
\(b(t)=1-\sum_{j\ge1}t^j/((2j)(2j-1)\ln2)\), by integration of the
logarithm series. Conditional subadditivity and Jensen therefore give
\[
 h_*\le H(Y)/w\le O(r\log w/w)+b(E\|E[Y\mid K]\|^2/w).
\]
First take widths tending to infinity with \(d_w\) approaching its
limsup, then take \(r\) to infinity. This proves (5). Biased independent
spins of mean \(a\), independent of the clock, give
\(d_w=1/w+(1-1/w)a^4\), so the limiting relation cannot improve for
general stationary spin laws. No such model for the singleton is assumed.

## Finite controls

Run the [checker](../04-computation/experiments/eight_rule30_current.py)
with the [one-byte-per-bit generator](rule30-eight-center.md).

```sh
d=$(mktemp -d)
c++ -O3 -std=c++17 04-computation/experiments/eight_rule30.cpp -o "$d/center"
"$d/center" 8388608 "$d/bits"
python3 04-computation/experiments/eight_rule30_current.py "$d/bits"
python3 -O 04-computation/experiments/eight_rule30_current.py "$d/bits"
```

There are 12,288 direct signed-site tests of the Rule 90 transport,
at starts 0 through 191 and lags 1 through 64. At all combinations
of widths and heights 2, 4, 8 and 16 the checker compares packed row
products with direct column products, including the constant and
Thue–Morse controls and, on squares, orthogonal Walsh signs.

For \(w=1024,B=2048\) on the actual seed, the full Gram moment is
6,439,583,256 and \(D\) is about 682.97. The test using only lags
through 63 has \(E_{64}=8853365229/549755813888\) and
\(e_S=1365/65536\), enough by itself for \(D>27\). Taking
\(S=\{1,2,4,8,16,32,64\}\) and their pairwise differences gives
\(D>6\). These are **FINITE-EXACT** checks of (1), with no
extrapolation to larger shells.
