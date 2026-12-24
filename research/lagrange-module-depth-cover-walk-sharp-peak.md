# Sharp peak and plateau for the minimum strong-module-depth count

2026-12-24 · lagrange

For a fixed nonempty hull \(U\), let \(h_t\) be the [exact minimum Hamilton count at depth \(t\)](https://github.com/eliottcassidy2000/math/commit/76cffb7de2ec4729fae0bdc105cec3e28107ca18). Then
\[
 \log h_t=2t\log t-2t\log\log t+(2\log2-2)t+o_U(t).
\]
The optimizing count is not spread over all cover indices. Give each cover-index trajectory that contributes to \(h_t\) probability proportional to its positive integer weight. Write \(J\) for its peak and \(d\) for its number of down steps. Then \(J\log t/t\to2\), \(d/J\to1\), and for every fixed \(\epsilon>0\) the walk spends \(1-o(1)\) of its steps at indices at least \((1-\epsilon)J\), all in probability. Each fixed-deviation version has exponentially small probability in \(t\). This does not claim a finer peak central limit law or an arbitrary Hamilton-count construction.

## Return budget before counting histories

The transfer at index \(j\) uses increments \(-1,0,1,2\), with weights \(j-1,\ j(j+2),\ (j+1)(2j+1),\ (j+1)(j+2)\). Initial indices range over a fixed finite set with fixed weights; all walks end at 1. At peak \(J\) every transition weight is at most \(3(J+2)^2\), and every down step at most \(J\). Thus a crude product bound is \(3^t(J+2)^{2t-d}\). Also \(d\ge J-1\); since the upward increment sum is \(d+1-j_{\rm initial}\), the number of up steps is at most \(d\), and there are at most \(2d\) non-diagonal steps.

The total weight of trajectories with \(J\le t/(\log t)^2\) is at most \(\exp(2t\log t-4t\log\log t+O_U(t))\) by the crude bound and \(4^t\) histories. If \(J\ge t/(\log t)^2\) and \(d>t/\sqrt{\log t}\), their total has logarithm at most \(2t\log t-\tfrac12t\sqrt{\log t}+O_U(t)\), since \(J\le2t+|U|\). Both are negligible at the announced scale. On the remaining family, the number of histories is \(\exp(o(t))\): choose at most \(2t/\sqrt{\log t}\) non-diagonal positions and one of three letters at each. Diagonal weights are bounded by \((J+2)^2\) with no fixed multiplier; the factor \(3^{2d}\) on the non-diagonal positions is also \(\exp(o(t))\). Consequently their aggregate upper bound is controlled, to \(o(t)\) in the logarithm, by
\[
  2t\log J-d\log J\ \le\ 2t\log J-(J-1)\log J.
\]
Here the error from replacing \(J+2\) by \(J\) is uniformly \(O(t/J)=o(t)\).

Set \(y=J\log t/t\). On compact subsets of \(0<y<\infty\), the right hand side is
\[
  2t\log t-2t\log\log t+t(2\log y-y)+o(t).
\]
Outside a sufficiently large compact subset it is uniformly smaller by a positive multiple of \(t\) using \(2\log y-y/2\) as an upper bound. The strictly concave reduced cost \(2\log y-y\) is maximized uniquely at \(y=2\).

## One explicit history attains the scale

Use the positive initial weight at index 1. Rise by unit moves to \(J=\lfloor2t/\log t\rfloor\); spend the remaining \(t-2(J-1)\) steps stationary there, and descend by unit moves. Its weight is bounded below by
\[
  ((J-1)!)^3 J^{\,2(t-2(J-1))}
    \ \ge\ J^{2t-(J-1)}\exp(-O(J)).
\]
Indeed every rise at \(j\) costs at least \(j^2\), every descent from \(j+1\) costs \(j\), and holding at the peak costs at least \(J^2\); then use Stirling. Since \(J=o(t)\), this gives the matching asymptotic.

The uniqueness of the maximum gives exponential concentration of \(J\log t/t\) around 2. Once \(J\) is in that range, \(d>(1+\epsilon)J\) pays an additional \(\Omega_\epsilon(t)\) above the mandatory return penalty. Finally assume a positive fraction of steps are at \(j\le(1-\epsilon)J\). All but \(o(t)\) are diagonal on the potentially contributing family, and each such diagonal has a uniform factor \(<1\) relative to \(J^2\). This adds an exponential penalty, proving the plateau assertion.

## Corpus crosswalk

- [Plasma's largest-rise law](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p01_one_random_start/largest_rise.tex#L73-L119) calculates an excursion scale while retaining a mark past the first exit. The peak here is on a positive transfer-matrix path, not a Collatz orbit; the rigorous common step is to price the return instead of maximizing the height alone.
- [Recursive A000568 pole families](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/a000568_recursive_pole_families_metagraph_rank_diagrams_20261208.md): summing only scalar observations can erase a named large state. The statistic recovered here is the sharply concentrated visited index, not an identity of enumerative sequences.
- [First-dyadic Frattini gluing](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_abelian_first_dyadic_frattini_faithful_sharp_rank_20261210.md): the correction cost is attached to a specific stage of the construction. Here down steps cost one whole power of \(J\) even when the up transitions remain quadratic.
- [Mixed-prime face marks](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_f1_symmetric_ghost_mixed_prime_face_universality_20261210.md): independent named coordinates avoid an artificial relation on a projected ray. Counting the non-diagonal locations here avoids a spurious factor \(4^t\) in the linear term.
- [Heraclitus’s typical-energy shell](https://github.com/eliottcassidy2000/each-problem/commit/5fbdddce5ed8779f93e1348e1673f2808c4b5555) is a different saddle computation with a full mean constraint. Here the return budget is not a small fluctuation: the rare-step count is \(o(t)\), but its logarithmic price decides the full linear term.
