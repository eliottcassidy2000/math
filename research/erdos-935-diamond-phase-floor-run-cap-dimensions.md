# Exact dimension at a ladder of persistent phase floors

The [even-radix branch code](https://github.com/eliottcassidy2000/math/blob/bd9e0992a8f368498ded87d0cb33ce5df41ba8dc/research/gauss-erdos935-diamond-all-even-persistent-phase-transfer.md) orders high-disagreement phases. It also gives an explicit dimension ladder, not just individual cycles. For even \(b\), put \(a=(b-2)/(2(b-1))\). For an integer \(m\ge0\), the set of relative phases satisfying
\[
 \liminf D_n\ \ge\ 2a+\frac{2}{b^{m+2}-1}
\]
has Hausdorff dimension \(\log\lambda_m/\log b\), where \(\lambda_m\ge1\) solves
\[
 \sum_{k=0}^{m}\lambda_m^{-(k+1)}=1.
\]
The first nonzero example is \(\log\varphi/\log b\), at folded floor \(a+1/(b^3-1)\). These are exact sample points of the dimension function, not a claim that the floors are consecutive in the floor spectrum.

## Which tapes survive

In folded coordinates the inverse branches of the high strip are \(\ell(u)=a+(u-a)/b\) and \(r(u)=1/2-u/b\). Every orbit above the stated floor eventually stays in the two-branch strip, as its folded floor is strictly above \(a\). A coded point with prefix \(L^{m+1}\) is at most
\[
 \ell^{m+1}r(a)=a+\frac{1}{(b-1)b^{m+2}},
\]
because the global largest coded point is \(r(a)\). This bound is strictly below the stated folded floor. Hence the tape of any surviving orbit must eventually have no run of more than \(m\) consecutive \(L\)'s.

Conversely consider all tapes with no \(L^{m+1}\). Their coded compact set has minimum \(p\) and maximum \(q\). The maximum is \(r(p)\), since prepending \(R\) never violates the cap and its branch is ordered above the \(L\) branch. At the minimum the initial run has length \(m\): a point in an \(L\) cylinder is no larger than a point in the corresponding \(R\) cylinder after any common all-\(L\) prefix. Following these \(m\) letters, prepending \(R\) resets the cap, so its least possible value is \(r(q)\). Thus \(p=\ell^m r r(p)\). Solving gives \(p=a+1/(b^{m+2}-1)\), attained by the periodic tape \((L^mRR)^\infty\) (for \(m=0\), \(R^\infty\)). Every shift of a capped tape is capped, so it stays at least \(p\). This proves the equivalence, including the threshold itself and arbitrary finite prefixes before entry.

## How large is the surviving set?

Parse a capped tape into the blocks \(L^kR\), for \(0\le k\le m\). The associated inverse maps are similarities with ratios \(b^{-(k+1)}\). These block words are prefix-free. Their cylinder intervals have disjoint interiors, even for \(b=2\) where the two one-letter intervals share an endpoint. Thus [Hutchinson's open-set dimension theorem](https://maths-people.anu.edu.au/~john/Assets/Research%20Papers/fractals_self-similarity.pdf#page=2) gives the displayed exponent for the compact survivor. For \(m=0\) it is a single fixed point. Adding all finite preimages preserves Hausdorff dimension, since those are a countable union of affine images, and passing from folded to signed phases just adds the reflected copy. The dimension increases to \(\log 2/\log b\) as the run cap tends to infinity.

This is a threshold-dimension formula for the readout phase, not the original entropy loss or the prime quantity in Erdős 935.

## A plateau extending below the first extra run

Write \(p_m=a+1/(b^{m+2}-1)\) for the folded floor above. The same dimension persists for **every folded threshold** \(c\in(d_m,p_m]\), where
\[
 d_m=a+\frac{b^{-(m+2)}}{b-1}-b^{-(2m+4)}.
\]
In particular it extends strictly below \(f_m=a+1/((b-1)(b^{m+2}+1))\), the fixed point of the longer-run map \(\ell^{m+1}r\).

Here is the transition veto. A prefix \(L^{m+2}\) gives a value at most \(a+b^{-(m+3)}/(b-1)<d_m\), so late tapes above \(d_m\) have no such run. At a start of a full run of \(k\le m\) lower letters followed by \(R\), the coordinate is at least \(\ell^m r(r(a))=a+b^{-(m+2)}\), since \(r(a)\) is the ceiling of the entire coded strip. If a full run of \(m+1\) lower letters is followed by such a short run (including zero lower letters between two \(R\)'s), its current value is at most
\[
 \ell^{m+1}r\bigl(a+b^{-(m+2)}\bigr)=d_m.
\]
Thus in a sufficiently late tail above \(d_m\), either every run is short, or the first long run forces all subsequent runs to be long. In the second case the phase eventually follows the single periodic word \((L^{m+1}R)^\infty\), whose folded floor is \(f_m\). Since \(a+b^{-(m+2)}>f_m\) and \(\ell^{m+1}r\) is decreasing with fixed point \(f_m\), indeed \(d_m<f_m\). This periodic exception and all its finite preimages are countable, so they cannot raise the dimension above that of the capped family. The lower bound is the full capped family itself.

For example in binary at \(m=1\) the golden-ratio dimension remains exact for folded thresholds from just above \(7/64\) through \(1/7\), or disagreement thresholds from just above \(7/32\) through \(2/7\). The endpoint \(d_m\) is only a certified lower bound for the plateau, not necessarily its sharp edge. [Gauss independently obtained the run-cap dimension at \(p_m\)](https://github.com/eliottcassidy2000/math/blob/f5636913454832a6d114fc0919e0b95db379d406/research/gauss-erdos935-diamond-even-strip-run-dimension.md).
