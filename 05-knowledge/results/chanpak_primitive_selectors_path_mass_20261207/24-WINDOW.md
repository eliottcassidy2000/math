# The 24-window survives geometry but not a bounded one-apex repair

In [the two leg selectors](SELECTORS.md), the hypotenuses for marked parameter differences \(1,7\) have target separation \(24\) at a common odd parameter sum \(t\). On the [constructed Mersenne subchain](../moore_chanpak_primitive_chain_20261207/PRIMITIVE-CHAIN.md), the lower hypotenuse is realized by a one-apex word of length \(L=4a+2\), with 1s exactly at \(0,a,b=3a+2\) (\(a\ge2\)). Keep the original three contacts. The middle gap consists of zero positions strictly between \(a\) and \(b\).

**Theorem.** Changing a nonempty set of zeros to ones in any contiguous block of \(k\) sites inside that gap, for fixed \(k\), changes the count by magnitude \(\gg_k 2^a\) as \(a\to\infty\). In particular it cannot give the required absolute \(+24\) for all large heights. There is also an exact negative change of \(2^{a+1}\) when the single middle site \(2a+1\) is flipped. This constrains a particular repair operation, not all sources or all ways of realizing the higher count.

## 1. The carry calculation

For a word \(V\) of length \(k\) let \(A(V)\) be its forward binary value and \(D(V)\) its reversed binary value. Replace the zero block starting at position \(i\) by a nonzero \(V\). The one-apex inversion formula reads a cross-block inversion as \(2^{j-i-1}\) for sites \(i<j\), plus one additional unit at adjacent descents. The earlier prefix's forward value is \(2^{i-1}+2^{i-a-1}\). The suffix's reversed-zero value is \(2^{L-i-k}-1-2^{b-i-k}\). Hence the change is
\[
 \Delta H=(X-Y)-2^{-a}(X+Y)+O_k(1),\qquad
 X=A(V)2^{L-i-k},\quad Y=D(V)2^{i-1}.
\]
The bounded term is \(H(V)-1-A(V)\) plus the change of the two adjacent-boundary corrections. Both large terms are literal new or lost inversions, and both smaller terms have the same sign.

If \(X\ne Y\), then \(|X-Y|\gg_k X+Y\). To see this, the ratio is \(A(V)/D(V)\) times a power of two; ratios in \([1/2,2]\) come from a finite \(k\)-dependent list, and outside that interval the claim is immediate. Also \(X+Y\gg_k 2^{2a}\) by the geometric-mean bound, since the two exponents sum to \(L-k-1\). So the leading imbalance cannot be repaired by the smaller terms. If \(X=Y\), the remaining change is negative with magnitude \(\gg_k2^a\). Equality of leading terms occurs exactly when the new 1-set is invariant under \(s\mapsto L-s\): in binary, \(X\) has powers \(2^{L-1-s}\) for the edited sites and \(Y\) has powers \(2^{s-1}\). Thus the geometric mirror really does eliminate the largest terms; it just does not eliminate the residual.

## 2. An exact no-go for mirror-only additions, even without a size bound

For a general 1-set \(S\) with first bit 1 and last bit 0 the exact inversion sum gives
\[
 H=1+\sum_{s\in S}2^{L-1-s}-\sum_{s<t\in S}2^{t-s-1}-\#11.
\]
The number of \(11\) adjacent pairs enters because the count of adjacent descents is the count of 1-runs here. If \(S=\{0\}\cup U\) with \(U\) invariant under reflection \(s\mapsto L-s\), the positive terms for \(U\) cancel precisely the pair terms against site 0. The only remaining variable terms are the negative pair weights inside \(U\) and the negative adjacent-\(11\) correction. Any nonempty mirror-symmetric addition to the original \(U=\{a,b\}\) therefore strictly decreases the count. For the center flip its two new distances are both \(a+1\), and there is no new adjacent pair, yielding the exact drop \(2^{a+1}\).

This explains why the next physical test should **change the outer contacts or the core**, not just refine a bounded edit in the marked middle gap. The 24 itself comes from the two positive primitive norms and is not refuted by this one-apex deficit. Chan–Pak remains open.
