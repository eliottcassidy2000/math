# Absolute control of synchronized bias on short intervals of actual rows

**PROVED.** The earlier [signed cancellation](DISCRETE.md) allows opposite biases to cancel. Here we control the average of the **absolute product**, down to a radius width which shrinks by a power. This statement uses the original integer signs and the moving sharp windows. It applies also to the deterministic weighted score with no random choices.

Write $X=j^{11}/H$, $T=\sqrt{jH}$, $j^7/16\le H\le 2j^{11}$, with $X\ge2$. Let $I$ be any contiguous interval of $N$ admissible rows in $[H,2H)$. Suppose $X\ll T\ll X^\tau$ for $1\le\tau\le3/2$. Define
$$
     \delta=\min\left\{\frac{21/2-5\tau}{56},\frac{3/2-\tau}{4}\right\},
       \qquad L_0=X^{-\delta},\qquad N_0=\frac{H}{T}L_0 .
$$
For the [permanent private-prime lists](../cassidy_peaks_20261230/UNWEIGHTED.md#one-allocation-with-private-primes-even-across-scale-ranges), almost surely and uniformly over the colors,
$$
 \boxed{\quad
   \sum_{h\in I}\frac{|D_i(h)D_a(h)|}{\sqrt X}
             \ll_\epsilon j^\epsilon (N+N_0).\quad}                 \tag{1}
$$
The colors may coincide. Deterministically, for [the original weighted integer score](../cassidy_peaks_20261230/INTEGER.md#the-finite-table),
$$
 \boxed{\quad
                \sum_{h\in I}|Q(j,h)|
             \ll_\epsilon j^\epsilon (N+N_0).\quad}                 \tag{2}
$$
These estimates also hold at $T\gg X^{3/2}$ with $\delta=0$. In particular they apply on every Cassidy return. A simultaneous event $\min_i |D_i(h)|\ge V X^{1/4}$ occurs on at most $O_\epsilon(j^\epsilon(N+N_0)/V^2)$ rows of $I$, with no independence of colors assumed. The pointwise versions of (1) for distinct colors and of (2) are **OPEN**.

## Give each harmonic its actual interval

Use $e(z)=\exp(2\pi i z)$. First fix any one interval of labels $J\subset(X/2,2X]$. For each of the following nonnegative weights $c_m$, we bound
$$
 \left(\frac1{L_0}\int_{s_0-C L_0}^{s_0+C L_0}
           \left|\sum_{m\in J} c_m e(ks\sqrt m)\right|^2 ds\right)^{1/2}
                       \ll_\epsilon j^\epsilon B_c                 \tag{3}
$$
for $s_0\asymp T$, fixed $C>0$, and $1\le |k|\le X^2$. Take

* $c_m=X^{-3/4}f(m)[D\mid m]$, $B_c=D^{-3/4}$, for squarefree $D\le2X$ and the fixed split-prime coefficient $f$ with primes greater than five in the weighted test,
* $c_m=X^{-1/4}[m\in\mathcal L_i]$, $B_c=1$, for the private lists.

Here and below the second case holds with probability one for all sufficiently large ranges. The two ingredients are a uniform estimate for a full divisor sum at **every dilation**, and the way in which a harmonic stretches its observation interval.

For the full sum first take
$$
      \sum_{m=dn}g(n) X^{-3/4}\phi(m/X)e(s'\sqrt m),\qquad
      g=r_2/4,\quad s'=ks,\quad 1\le d\le2X ,
$$
where $\phi$ is any fixed smooth cutoff on a compact subinterval of the positive axis. We claim its norm in (3) is $\ll_\epsilon X^\epsilon d^{-3/4}$. For $|k|\ge X^\delta$ the interval in $s'$ has length comparable to or greater than one. Use a positive majorant of the normalized interval measure with Fourier support of width $O(1)$, as at the end of [STRIPS](STRIPS.md#an-actual-short-interval-in-radius). Each label has $O(1+\sqrt X/d)$ partners by the spacing of the squared frequencies. Thus the squared norm is
$$
         \ll_\epsilon X^{-3/2+\epsilon}(X/d)(1+\sqrt X/d)
                    \ll_\epsilon X^\epsilon d^{-3/2}.
$$
This also proves the claim at every location for $\delta=0$.

For smaller harmonics put $z=\log_X |k|$, $\delta'=\delta-z$. The interval in $s'$ has width comparable to $X^{-\delta'}$, and $|ks_0|\ll X^{\tau+z}$. Apply the [two-factor difference proof](STRIPS.md#keeping-both-differences) with width exponent $\delta'$ and radius upper exponent $q=\tau+z$. This use is only of the local norm calculation, with no order-160 tails. For precision, put $b=(q+7\delta')/3$, $a=1-b$. The seven sufficient comparisons from that calculation are
$$
\begin{gathered}
 5/8-6\delta',\qquad a-4\delta',\qquad 5/2-5\delta'-3b,\qquad
 1-9\delta',\qquad 1/2-4\delta',\\
                  3/2-q-4\delta',\qquad 3/2-q-14\delta'+2a
                     \quad\text{all nonnegative}.
\end{gathered}
$$
The first uses the same lower radius exponent $5/8$. In the mixed terms the dilation exponent $\xi=\log_X d$ enters as $2\xi+4(\delta'-\xi/2)=4\delta'$ or $2\xi+14(\delta'-\xi/2)\le14\delta'$. The seven minima on $1\le\tau\le3/2$, $0\le z\le\delta$ are $1/28,5/112,9/28,13/112,3/28,0,0$. Thus the width at the fundamental harmonic suffices for **all** harmonics. Applying the fundamental width to the larger radii without stretching would lose this property.

A sharp interval $J$ is allowed in place of $\phi$. Choose a fixed smooth cutoff equal to one on $[1/2,2]$. In the variable $y=\sqrt{m/X}$ put the two jumps at gaps between consecutive sampled values and smooth them inside gaps of width $c/X$. The resulting multiplier equals the indicator on all sampled values in the support. Its Fourier transform is bounded by $O_A((1+|v|)^{-1}(1+|v|/X)^{-A})$ by smoothing an interval with a compact bump. In (3) the modulation translates $s'$ by $v/\sqrt X$. Up to $|v|\le X^{5/4}$ the translation is $O(X^{3/4})$, preserving the lower and upper ranges for smaller harmonics. Above that cutoff arbitrary inverse powers cover the trivial sum and the dilation factor. Minkowski costs just a logarithm. The same proof allows a fixed smooth multiple of the indicator.

## Returning to the two sets of labels

For $f(m)[D\mid m]$ use the [Euler factors for prescribed primes](SPARSE.md#three-hilbert-space-estimates) with the fixed lower threshold 5. The absolute dilation sum at exponent $3/4$ costs $\ll 8^{\omega(D)}D^{-3/4}$, which proves (3) in the first case. In the private-list case the normalized mean is $X^{-1/4} f_Y(m)m^{-1/2}$, corresponding to the smooth multiple $(m/X)^{-1/2}$ of $X^{-3/4}$ in the same estimate. With $P=2^L$ as in the permanent allocation the cost of the excluded small primes is $P^{o(1)}$.

Apply the [Hilbert norm sampling proof](SPARSE.md#three-hilbert-space-estimates) to the normalized integral in (3). Here $X\le16P^4$ and all labels of $J$ lie in the allocated universe through $32P^4$. Only those labels are sampled. The moment product runs to $32P^4$ instead of $2P$, keeping $\log\log(32P^4)=O(\log L)$. For the last independent draws the individual vector norms are $O_C(X^{-1/4})$ and the conditional count bound $O(\sqrt X)$ follows on dyadic windows through $32P^4$ as there. In particular the actual counts are $O(\sqrt X)$ too. The proof needs only polynomially many norm tests in $P$, and $P^{o(1)}=j^{o(1)}$ here. It does not require the cap restriction $s_0\sqrt X\le P$ used for the earlier simultaneous alignment statement.

For uniformity one can round $X$ up to a dyadic number, using the wider fixed support $[1/4,2]$, and round $L_0$ up to a dyadic length, enlarging $C$ by a fixed factor. The eligibility of the estimates just proved is unchanged up to fixed factors. There are polynomially many label endpoints, harmonics and centers on a mesh $P^{-20}$, since $T\ll P^6$ and $X\le16P^4$. At each mesh cell with admissible tests of the given rounded scales use any one admissible center with an enlarged constant $C$. Its interval covers the others and the normalizations are comparable. This proves the asserted simultaneous form of (3).

## Integer samples and jumps

It suffices to treat blocks of at most $N_0$ rows within $[H,2H)$, using the right side $O_\epsilon(j^\epsilon N_0)$ each time. Here $N_0\gg X^{3/4-\delta}$ since
$$
                 \sqrt X\,T/H=X/j^5\ll X^{-1/4}.
$$
Freeze the moving label interval at the first row. Each endpoint moves by $O(XL_0/T)=O(1)$, changing the normalized sum by at most $O_\epsilon(j^\epsilon B_c)$ per row. In the divisor case this uses $D\le 2X$. Replacing $X_h^{-3/4}$ by $X^{-3/4}$ in a squared bound only changes a fixed factor.

Around each radius $s_h=\sqrt{jh}$ take disjoint intervals of length $cT/H$ with sufficiently small fixed $c$. All lie within $O(L_0)$ of the initial radius. For any $s$ in such a cell the displacement in $s\sqrt m$ from its grid value is $O(X^{-1/4})$. Write $\sigma(x)=\operatorname{sgn}\cos(2\pi x)$, smooth it with a nonnegative bump at width $r=X^{-1/4}$ to get $P_r$, and use a smooth majorant $J_r$ of height $O(1)$ on enlarged jump neighborhoods. Then
$$
           |\sigma(s_h\sqrt m)-P_r(s\sqrt m)|\le J_r(s\sqrt m).
$$
For bounded $X$ the claims are trivial, so one can assume these neighborhoods small. The constant coefficient of $P_r$ is zero and that of $J_r$ is $O(r)$. For either function the nonconstant coefficients have sum of absolute values $O(\log X)$ and tail above $X^2$ smaller than any fixed inverse power. The constant cost fits since
$$
                 r\sum_{m\in J} c_m \ll_\epsilon j^\epsilon B_c
$$
by the divisor and count bounds. Apply (3) and the triangle inequality for the two Fourier series. Nonnegativity of $c_m$ lets the majorant control the error. Integrating the cell inequalities and dividing by the cell length now gives
$$
       \sum_{\text{block}}\left|\sum_{m\in J}c_m b(jhm)\right|^2
                    \ll_\epsilon j^\epsilon N_0 B_c^2 .
$$
Here $b(jhm)$ is the original sign, evaluated exactly on the integer grid. For (1) apply Cauchy–Schwarz. For (2) apply the [Möbius sum of squares](SIGNS.md#the-weighted-score-without-trimming), then sum $D^{-3/2}$. Covering $I$ by the blocks proves both assertions.

## What one exceptional peak can still do

At $T\asymp X^{41/40}$ we have $\delta=43/448$, $H/T\asymp X^{37/48}$, so $N_0\asymp X^{907/1344}$. A radius resolution length $X^{-1/2}$ contains order $X^{13/48}$ rows. The new estimate allows a fraction $j^\epsilon X^{-1/40}$ of a block at simultaneous normalized height $X^{1/80}$. This is still as many as $X^{849/2240+o(1)}$ resolution lengths in that block. Even perfect synchronization across colors need not occupy the fraction prohibited by (1). A proof on this route needs to reduce the permitted concentration further, or propagate peak mass beyond those cells. No lower bound for the duration of a high sign score is assumed.

**FINITE-EXACT.** Run `python3 -B cells.py | diff -u cells.out -` here. The [checker](cells.py) evaluates the seven affine tests on the vertices of the two polygons cut at $\tau=7/6$ and the row scales in [the output](cells.out).
