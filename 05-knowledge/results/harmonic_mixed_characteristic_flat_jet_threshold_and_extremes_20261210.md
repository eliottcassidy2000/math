# Exact mixed-characteristic threshold for a flat jet overlap

[Hadamard's Frobenius packets](https://github.com/eliottcassidy2000/math/commit/83a25f86cf222066c52ec34bb636919a04eef130) show that two equal jets of length \(p^k\) have a completely flat defect in characteristic \(p\). Here is the sharp cost of retaining that flatness in mixed characteristic, together with exact first and last Smith readings in every unequal-length case.

Let \(O\) be a mixed-characteristic DVR with residue characteristic \(p\), \(e=v(p)\). Let two nodes have gap \(\delta\) with \(w=v(\delta)>0\), and prescribe jets of lengths \(r\ge s\ge1\). Drop the \(r\) unit Smith factors established by evaluating the first node, and denote the remaining \(s\) defect valuations by \(\alpha_1\le\cdots\le\alpha_s\).

**Flatness threshold.** Write \(k=v_p(r)\). When \(s>p^k\), the defects are never flat. When \(s\le p^k\), they are flat (all equal to \(rw\)) if and only if
\[
 e(k-v_p(j))\ge jw\quad(1\le j<s).
\]
The condition is vacuous for \(s=1\). In particular, for two equal jets of length \(r=s=p^k>1\), exact flatness is equivalent to
\[
\boxed{\,e\ge(p-1)p^{k-1}w\,}.
\]
An unramified dyadic gap of valuation one therefore retains full Frobenius flatness at length 2 and loses it at every larger dyadic power.

## The two extreme readings

After row and column operations, the remaining matrix is multiplication by \((x+\delta)^r\) on \(O[x]/x^s\); this is the two-point reduction in the [odd-ladder calculation](https://github.com/eliottcassidy2000/math/commit/cb500824774c003f8204cd8d22d1b0d77324c3d8). Its entries and those of its fraction-field inverse give directly
\[
\begin{aligned}
\alpha_1&=\min_{0\le j<s}\left((r-j)w+e\,v_p\binom rj\right),\\
\alpha_s&=\max_{0\le j<s}\left((r+j)w-e\,v_p\binom{r+j-1}{j}\right).
\end{aligned}
\]
The first is the ideal of all entries. The negative of the second is the minimal entry valuation in the inverse, obtained by the negative-binomial expansion. Between them lie the intermediate factors, which are not asserted to follow from the extremes. Their sum is \(r s w\), since the multiplication matrix is triangular with diagonal \(\delta^r\). Thus flatness holds exactly when the smallest valuation is \(rw\).

At \(0<j<p^k\), both binomial valuations in the display are \(k-v_p(j)\). Factor out \(r/j\); the residual binomial is either \(\binom{r-1}{j-1}\) or \(\binom{r+j-1}{j-1}\). The first is a unit by the low \(k\) digits of \(r-1\), all \(p-1\). The second is a unit because adding \(r\) to \(j-1<p^k\) produces no carry. At \(j=p^k\), \(\binom rj\) is a unit. This proves the stated general flatness test.

For equal length \(p^k\), the extremes are symmetric around \(rw\). Their common deviation is
\[
D=\max\left(0,\ \max_{0\le h<k}
 \bigl[(p^k-p^h)w-(k-h)e\bigr]\right).
\]
At fixed \(h=v_p(j)\), the largest allowed \(j\) is \(p^k-p^h\). The ratio \((p^k-p^h)/(k-h)\) is the average of the increasing increments \((p-1)p^u\), \(h\le u<k\), maximized at \(h=k-1\). This proves the boxed threshold. More finely, neighboring lines cross at \(e=(p-1)p^h w\), giving the complete piecewise-linear spread even before the packet becomes flat.

This distinguishes equality of characteristic from ramified mixed-characteristic descent. A Frobenius packet of size \(p^k\) is formally flat modulo \(p\), but realizing a flat integral overlap has the displayed sharp ramification requirement. The result concerns local Hasse jets, not a global identification of the absolute shtuka comparison.
