# The first extra shrink is a run-parity event

For the [bounded Gilbreath reflection register](https://github.com/eliottcassidy2000/math/blob/1f2d825a1b034113f7f0054d0f79344796e3f056/research/gilbreath-hole-ledger-bounded-reflection-register.md), use the alphabet \(\{m,A\}\) with \(0<m<A\). The [fair-driver result](https://github.com/eliottcassidy2000/math/blob/6ed48c909f4f0386b9c38edad79642074229d4ee/research/gilbreath-restricted-fold-fairness-versus-reset.md) gives peak surviving width \(D=\max(m,A-m)\) after the first \(m\). Here is the exact criterion for keeping that width in an arbitrary word, and the clock for leaving it under a biased iid driver. The [prime residue atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) is a useful distinction: this parity is a named run observable, not a test on individual gap frequencies.

## Finite word criterion

Before the first \(m\), width remains \(A\). After the first \(m\), the width remains \(D\) if and only if every *completed* run of \(A\)'s between successive \(m\)'s has:
- **odd length** if \(2m<A\);
- **even length** if \(2m>A\);
- either parity if \(2m=A\).

In particular the next \(m\) after the first offending run is exactly the first chronological crossing below \(D\).

To prove it, evaluate a fixed word in address order, reversing the chronological word. Initial full-register reflections \(F_A\) do not matter. The first \(m\) in address order gives the interval \([0,D]\). A width-\(D\) interval is determined by its lower endpoint \(l\in[0,A-D]\); \(F_A\) reflects \(l\) to \(A-D-l\). When \(2m<A\), the only width-preserving use of \(F_m\) is at \(l=m\), where it translates back to \(l=0\). When \(2m>A\), \(F_m\) preserves width only at \(l=0\), where it reflects the interval onto itself. If \(2m=A\), either endpoint \(0,m\) works and returns to \(0\). The labels of completed runs, including their parity, are unchanged upon reversal. Any violation causes a strict shrink at an address-order step, and subsequent image widths cannot increase. This proves the finite criterion for every chronological prefix as well.

## Exact iid clock for that crossing

Let \(u\) be the probability of \(m\), \(v=1-u\) that of \(A\), with \(0<u<1\). From one \(m\) to the next, the intervening run length \(J\) has probability \(u v^j\) at \(j\ge0\), independently for successive runs. The length of the corresponding block is \(J+1\). Its two parity generating functions are
\[
 E(z)=\frac{uz}{1-v^2z^2},\qquad O(z)=\frac{uvz^2}{1-v^2z^2}.
\]
The total number of folds to first drop below \(D\) has generating function
\[
 \frac{uz}{1-vz}
 \begin{cases}
   E(z)/(1-O(z))&2m<A,\\
   O(z)/(1-E(z))&2m>A.
 \end{cases}
\]
The first factor waits for the first \(m\), and the geometric series is over permitted complete runs before the first forbidden one. The exact means are \((2+v)/u\) and \((1+2v)/(uv)\), respectively. At \(2m=A\), no later drop is possible under this alphabet. This clock is only for the first crossing below \(D\). In particular for the largest two centers it stops well before a full parity reset at large cap, so it does not replace the [full reset clock](https://github.com/eliottcassidy2000/math/blob/64466ac03c0fdf4b054ec67428882034e9345281/research/gilbreath_adjacent_random_fold_exact_clock_20261215.md).

Replay: for each \(2\le A\le9\), each \(1\le m<A\), and all \(2^{10}\) ten-letter words, reverse and update the two interval endpoints by the folds, then compare width against the completed-run parity test. All 36,864 tests match. This is a synthetic two-center result; it does not show that actual consecutive-prime folds satisfy or violate the run condition.
