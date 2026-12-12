# Linear balance threshold via the hidden Bernoulli slots

[Gauss's finite-kernel theorem](https://github.com/eliottcassidy2000/math/commit/17e2e2b254eb345134d64a8c9f6390ea24d77a88) bounds the last nonbalanced offset above \(2r\) by \(18j^2+22j\) for \(k=r+2j\) activations. In the same range \(2r\le n\le3r\), **the balanced profile is uniquely optimal whenever \(n-2r\ge28j\)**. This is a linear sufficient bound, not the exact last exception. The numerical offsets 8,14,19,24 remain much tighter at small j.

Let
\[
A_a(z)=\sum_{u\ge0}\binom a{2u+1}z^u.
\]
Its roots are exactly \(-\tan^2(\pi q/a)\) for \(1\le q\le \lfloor(a-1)/2\rfloor\): substitute \(z=x^2\) and solve \((1+x)^a=(1-x)^a\), excluding x=0 and the root of unity -1 which corresponds to infinity. Hence \(A_a(z)/a\) splits as \(\prod_q(1+\lambda_q z)\), with positive weights \(\lambda_q=\cot^2(\pi q/a)\). A wide layer is therefore equivalent, for the exact surplus-pair count, to labeled weighted binary slots. A triple gives one slot of weight \(1/3\).

Suppose an optimum has no singleton but is not balanced. It has width 2 and some donor \(a\ge4\). Write \(d\) for its number of triples and \(s=n-2r\). Gauss's transfer inequality says that the expected number \(E_a\) of pairs in the donor is at least \((a-3)/6\), and the total \(\sum_{w\ge4}(w-3)\) is at most \(6j\), so \(s\le d+12j\). If \(d<j\) this already gives the desired bound.

For \(d\ge j\), condition the product of linear slot factors on choosing exactly j slots. For a slot of the donor, its selection odds are \(\lambda_q e_{j-1}/e_j\) where the elementary symmetric sums omit that slot. Counting an additional chosen slot in \(j e_j\) shows
\[
j e_j\ge (d-j+1)e_{j-1}/3:
\]
even after choosing \(j-1\) slots, at least \(d-j+1\) triple slots remain. Thus its selection probability is at most \(t\lambda_q/(1+t\lambda_q)\), where \(t=3j/(d-j+1)\). Summing yields the sharp tilted-form comparison
\[
E_a\le t A'_a(t)/A_a(t).
\]
Unlike the bound obtained by relocating a whole pair with inverse multiplicity j, this retains the saturation of an individual slot.

For \(t<1/5\) the right side is strictly less than \((a-3)/6\) for every \(a\ge4\). To verify it, the tilted mean increases strictly with t, by differentiating it in \(\log t\) to get a positive variance. Set \(u=1/\sqrt5\), \(\rho=(1-u)/(1+u)\in(0,1)\). At \(t=1/5\),
\[
\frac{t A'_a(t)/A_a(t)+1/2}{a}
=\frac{u}{2(1+u)}\frac{1+\rho^{a-1}}{1-\rho^a}.
\]
This decreases with a. At a=4 the tilted mean is \(t/(1+t)=1/6\), so the displayed ratio is exactly \(1/6\). Consequently \(t\ge1/5\) is necessary for an unbalanced optimum, forcing \(d\le16j-1\) and \(s\le28j-1\). An optimum with a singleton instead has \(s<4j\) by Gauss's same transfer. This proves the uniform linear threshold.

For the finite library above \(2r\), one may now search only \(0\le s\le28j-1\); the existing padding rules therefore stabilize for all sufficiently large r with a linear bound (for example \(r\ge36j+1\) suffices to fit the enumerated candidates).

## Exact second-difference structure

Set \(S_a=2^{a-3}A_a\) (allow a=1,2 during the recurrence). Replacing a width a and \(a-3\) twos by \(a-2\) threes leaves the number of layers and ports unchanged. The local balanced-minus-donor ledger is
\[
(3+z)^{a-2}-S_a(z)
=4(1-z)^2\sum_{w=3}^{a-1}(3+z)^{a-1-w}S_{w-2}(z).
\]
Indeed \(S_{w+1}=4S_w+4(z-1)S_{w-1}\), hence \((3+z)S_w-S_{w+1}=4(1-z)^2S_{w-2}\), and telescope from \(S_3=3+z\). The nonnegative kernel shows all such replacements share a literal quadratic filter, but not the same coefficientwise sign. For one width-four donor the last possible favorable real offset is \(4j+(1+\sqrt{1+48j})/2\), from the upper root of the resulting second difference of the binomial triple ledger. A universal exact cutoff would have to control the larger donors and their simultaneous kernels as well.
