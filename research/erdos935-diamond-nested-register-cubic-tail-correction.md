# The nested distance register has an exact cubic tail correction

[Euler’s nested dyadic register](https://github.com/eliottcassidy2000/math/commit/a61a9947eb0c5daed3033d0d88eeb8b30881cf8b) attains the [sharp quadratic loss](https://github.com/eliottcassidy2000/math/commit/2d5494949babaf83a1bfa0c125bf4413d011e4f9) but leaves the fine phase free. The next order is \(M^{-3}\), with a convergent series from the finitely resolved outer tail at physical scale \(M^3\). Here is that coefficient for the nested address and for a one-parameter family of outer cut choices with the same number of names.

Use \(d\mu=2t\,dt,\ R_v(t)=R(vt)\), \(J(f)=\int f\log(f/\bar f)\,d\mu\), and the metric \(A\) from the quadratic law. Put
\[
 S=\int_0^\infty A(v)^{1/3}dv,\quad L_0=S^3/12,\quad
 a_\infty=2\int_0^\infty w^3 R'(w)^2/R(w)\,dw,\quad
 K=3a_\infty^{1/3}/S .
\]
Let \(q(v)=S^{-1}\int_v^\infty A(w)^{1/3}dw\), so \(q(v)\sim K v^{-1/3}\). Fix \(\tau>0\). Use \(M\) labels: a default tail \(0\le q<\tau/M\) and \(M-1\) equal metric intervals covering the remainder. For \(\tau=1\) and \(M=2^B\), this is exactly the nested \(B\)-bit address with the last bucket taken as the default in the edge coefficient.

Put \(h(x)=x\log x-x+1\), and define physical-scale losses
\[
 \begin{split}
 {\cal T}(z)&=\frac4z\int_0^\infty t\, h(R(t))\,dt,\\
 {\cal B}(a,b)&=4\int_0^\infty t
 \left[\int_a^b h(R(wt))dw-(b-a)h\left(\frac1{b-a}\int_a^b R(wt)dw\right)\right]dt .
 \end{split}
\]
Then if \(D_{M,\tau}\) is the missed large-horizon information coefficient,
\[
 D_{M,\tau}=\frac{L_0}{M^2}+\frac{\Lambda(\tau)}{M^3}+o(M^{-3}),
\]
where
\[
 \Lambda(\tau)=(2-3\tau)L_0+{\cal T}(K^3/\tau^3)
 +\sum_{j=0}^\infty
 \left[{\cal B}\left(\frac{K^3}{(\tau+j+1)^3},
                     \frac{K^3}{(\tau+j)^3}\right)-L_0\right].
\]
The series converges absolutely, with tail \(O(1/J)\) after \(J\) terms for fixed \(\tau\). This is a coefficient for these prescribed registers, not a next-order optimization over arbitrary labels.

## A symmetric Taylor step removes the bulk fourth-order error

For a finite physical cell of length \(\Delta\) and midpoint \(v_*\), write \(V=1+v_*\). Its exact loss is \(2[\int_{\rm cell}J(R_v)dv-\Delta J(\bar R)]\). For \(\Delta/V\) small,
\[
 \mathrm{loss}=\frac{A(v_*)\Delta^3}{12}+O(\Delta^5/V^6)
             =L_0(\Delta q)^3+O(\Delta^5/V^6).
\]
The earlier leading estimate with an \(O(\Delta^4/V^5)\) error would not suffice to sum the next term. Use a centered Taylor expansion: the linear terms cancel against \(J(\bar R)\), and the order-three integrands around the midpoint are odd. More explicitly \(\|\partial_v^k R_v\|_\infty=O(V^{-k})\), \(\|\partial_v^k R_v\|_2=O(V^{-k-1})\) for \(k\ge1\); the smooth fourth-order entropy remainder is bounded by \(C\|d\|_\infty^2\|d\|_2^2\) for a perturbation \(d\). The mean profile differs from the midpoint by \(O(\Delta^2)\) in the corresponding norms, and its own quadratic term after multiplication by \(\Delta\) is \(O(\Delta^5/V^6)\). This gives the first equality. For the second, midpoint integration of \(A^{1/3}\) uses its second derivative \(O(V^{-10/3})\), which follows by differentiating the metric using the same norm bounds and \(A\asymp V^{-4}\).

Index finite bands from the outer cut inward by \(j=0,1,\ldots\). Their common metric width is \(d_M=(1-\tau/M)/(M-1)\). Since \(q\asymp V^{-1/3}\) and \(A^{1/3}\asymp V^{-4/3}\), a band at index \(j\) satisfies \(\Delta/V=O_\tau((j+1)^{-1})\) for \(j\) larger than a fixed constant, and \(\Delta^3/V^4=O(M^{-3})\). Thus the \(M^3\)-normalized errors from the centered Taylor formula are dominated by \(C_\tau/(j+1)^2\). This applies all the way to the innermost band.

## Resolve each outer band before summing

For each fixed \(j\), the physical endpoints divided by \(M^3\) tend to \(K^3/(\tau+j+1)^3\) and \(K^3/(\tau+j)^3\). In a cell with endpoints on this scale, set \(v=M^3w,\ t=M^{-3}t'\). The density \(2t\,dt\) contributes \(M^{-6}\) while \(dv\) contributes \(M^3\). The pooled marginal subtraction \(h(\bar R_v)\) is negligible, because \(\mathbb E(1-R_v)=O(v^{-2})\). Exponential decay in \(wt'\) dominates the resulting integral on each fixed outer band; the exact rescaled loss tends to \({\cal B}(a,b)\). The same scaling in the default tail gives \({\cal T}(K^3/\tau^3)\), using \(\int t\,h(R(wt))dt=w^{-2}\int t\,h(R(t))dt\). The uniform summable discrepancy from the centered formula now permits summation over the outer-band indices. Finally
\[
 (M-1)L_0 d_M^3=L_0/M^2+(2-3\tau)L_0/M^3+O(M^{-4}),
\]
which explains the separate budget term in \(\Lambda\).

The next-order information is therefore attached to actual outer-cell names, not to the unmarked \(M^{-2}\) norm. The [first-hit boundary mark](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) motivates resolving the farthest scale before summing, the [Paley Gram carry frame](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034) keeps a marginal subtraction distinct from the mixed read, and the [wired seam comparison](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) suggests accounting for the terminal seam separately from the common grid metric. This is the iterated edge coefficient of the limiting pulse model.
