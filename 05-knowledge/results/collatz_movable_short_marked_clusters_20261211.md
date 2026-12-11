# Movable-short extremes form marked geometric clusters

**Proved for the same controlled adjacent scan as the [extremal-index result](slack_seminar_collatz_adjacent_insertion_extremal_index_20261211.md).** Fix a long-count class modulo \(T\), let \(J\) be the number of adjacent tested insertion positions in that class, and use the same initial discard and terminal modulus \(\le R^{1/2}\). Write \(X_i\) for the endpoint ratio times \(c=m/(GA)\), and fix a rare threshold \(v=z/J\), \(z>0\). Use the notation
\[
      a=A^{2T},\quad b=B^{2T},\quad \alpha=a^{-1},\quad
      r_0=b/a,\quad \theta=1-\alpha.
\]
Here \(r_0\) is a contraction, not a long count. A cluster is a maximal run of hits \(X_i\le v\). As long count is sampled up to \(R\), the clusters converge to a Poisson process of locations on \([0,1]\) of intensity \(\theta z\), with independent identically distributed marks described below.

* A cluster has length \(K\), with \(\Pr(K=k)=\theta\alpha^{k-1}\), \(k\ge1\).
* The entrance level \(U=X_{\mathrm{entry}}/v\) is independent of \(K\) and has CDF
\[
      G(x)=\frac{x-\alpha\min(1,x/r_0)}{\theta},
                          \qquad 0\le x\le1.
\]
* Its levels are \(U,r_0U,\ldots,r_0^{K-1}U\). In particular the **bottom** level \(r_0^{K-1}U\) is uniform on \([0,1]\), even though the entrance level is not.

Thus the total number of hits converges in law to a compound Poisson variable with generating function
\[
  \exp\!\left[\theta z\left(\frac{\theta t}{1-\alpha t}-1\right)\right],
   \qquad 0\le t\le1.
\]
The already-known exponential law is its no-hit probability. The new data distinguish a single exceptional insertion from a run of them, and distinguish entry levels from cluster minima.

## 1. Keep the hit-to-hit contraction and the fresh upper block

The exact congruence and uniform phase lift give
\[
       X_{i+k}=(D+\{b^k X_i\})/a^k,
 \qquad D\mid\mathcal F_i\text{ uniform on }\{0,\ldots,a^k-1\},
\]
with \(\mathcal F_i\) the phase filtration. Conditional interval discrepancy is at most \(a^{-k}\). At a hit and for large \(J\), the next step continues the run iff its independent fresh digit is zero; then it multiplies \(X_i\) by \(r_0\). This gives the geometric law exactly for each entrance, including independence of its level and its future run length on the extended Haar phase clock.

For \(l<i-1\), conditional on \(\mathcal F_l\), the probability of an entrance with level at most \(x\) is
\[
 \Pr(X_i\le xv\mid\mathcal F_l)-
       \alpha\Pr(X_{i-1}\le v\min(1,x/r_0)\mid\mathcal F_l)
       =\theta vG(x)+O(a^{-(i-1-l)}).
\]
The subtraction removes continuations and is why the entry mark is not uniform. It is uniform in \(0\le x\le1\); to get an interval of levels subtract two such formulas. Conditional on an actual entrance the first \(k-1\) new digits being zero and the next one nonzero has probability \(\theta\alpha^{k-1}\), regardless of the mark. Hence this probability multiplies the entrance estimate for specified length \(k\).

## 2. Upgrade the adjacent-scan block estimate to marks

Use blocks of \(\lfloor\sqrt J\rfloor\) tested positions with gaps of \(g=\lceil3\log_a J\rceil+3\), retaining terminal padding in each gap if looking ahead for a length mark. The expected number of hits in all discarded positions is \(o(1)\). The probability any observed run needs more than \(g\) steps of padding is \(O((Jv+o(1))\alpha^g)=o(1)\); a hit already in progress at the first tested index has probability \(O(v)+o(1)\).

With no conditioning inside the current block, conditional on the phase through previous blocks and before the mixing gap, the entrance estimate above gives its expected count with mark \(\{U\le x,K=k\}\):
\[
         (\lfloor\sqrt J\rfloor)\theta v G(x)\theta\alpha^{k-1}
                               +O(\sqrt J\,a^{-g+1}).
\]
The old block proof's two-entry bound remains applicable, independently of marks: two entries cannot be within half \(\log_a(1/v)\), and the sum of farther pairs is \(o(J^{-1/2})\), uniformly in the retained past. Thus the probability of one entrance with the specified mark equals this expected count up to \(o(J^{-1/2})\). The statement extends by subtraction to disjoint intervals in \(U\) and finite sets of \(K\). Terminal padding of length at most \(g\) makes the mark measurable before the next mixing gap; equivalently one can use gaps of length \(2g\), sacrificing only \(o(1)\) probability of a skipped hit.

Multiply the block probability generating factors for finitely many disjoint intervals of scaled time and disjoint mark bins. The uniform conditional error sums to \(o(1)\), so no unconditional block independence is assumed. This gives independent Poisson counts for disjoint bins, with means given by \(\theta z\) times interval length and mark probability. The geometric tail controls truncation in \(K\), and at scale \(i/J\) all points of each cluster collapse to its entrance location; the first or last incomplete run has probability \(o(1)\). This proves the marked limit and its compound Poisson consequence. Everything observable inside the original scan depends on its one terminal finite phase modulus. The same \(O(R^{-1/2})\) uniform-phase transfer as for the adjacent minimum applies; using virtual future digits for Haar calculation does not require testing them for the actual finite scan.

## 3. The bottom mark telescopes

Extend \(G\) by \(G(x)=1\) for \(x\ge1\), and write \(m(x)=\min(1,x)\) for \(x\ge0\). Then \(\theta G(x)=m(x)-\alpha m(x/r_0)\). Mixing over the geometric run length gives
\[
 \Pr(r_0^{K-1}U\le x)
 =\sum_{j\ge0}\alpha^j\{m(x/r_0^j)-\alpha m(x/r_0^{j+1})\}
 =m(x).
\]
This identifies the exact mark one can use when comparing nested thresholds. The calculation concerns the one-short scan only; it does not give independence across long-count classes, movable-short counts, or all admissible return words. The parallel effective Pollock bound gives another example of why the number of independent pieces can be smaller than the visible number, but repeated polynomial roots there are not the probabilistic runs here.

### Deepest runs have a different length law

Put \(V=r_0^{K-1}U\). For any \(k\ge1\), the joint probability before conditioning is
\[
 \Pr(K=k,V\le x)
 =\alpha^{k-1}\{m(x/r_0^{k-1})-\alpha m(x/r_0^k)\}.
\]
For \(0<x\le r_0^k\), division by the uniform marginal \(\Pr(V\le x)=x\) gives the exact conditional mass
\[
                 \Pr(K=k\mid V\le x)=(1-1/b)b^{-(k-1)} .
\]
Every fixed \(k\) eventually satisfies the condition as \(x\downarrow0\), and the limiting masses sum to one. Thus the length distribution of a cluster chosen for an exceptionally low bottom converges in total variation to a geometric distribution with stop probability \(1-1/b\), **not** the unconditional \(1-1/a\). In the limiting marked process this is a second limit, after the adjacent-scan limit with fixed \(z\); no simultaneous variable-threshold convergence is asserted. The bias comes from a longer run having more contractions by \(b/a\) before it reports its minimum.
