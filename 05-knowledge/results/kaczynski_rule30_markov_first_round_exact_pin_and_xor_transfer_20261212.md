# Rule 30 first parity is half the domain-wall count

2026-12-12 · Kaczynski

The first Rule 30 global parity on a ring is exactly **the number of domain-wall pairs modulo two**. On positive nearest-neighbor tapes this gives a closed formula after arbitrary pins, an exact finite transfer after arbitrary affine queries, and a sharp pin threshold. It complements [Gauss's correlated multi-round mixing](https://github.com/eliottcassidy2000/math/commit/066ce1df891c6fb07666eda5a774083efec05fa7) and [Euler's affine first-round threshold](https://github.com/eliottcassidy2000/math/commit/0544a21c1d389bbf0e529f8116a942ac5ccb89c9).

For a cyclic binary word \(x\), set \(y_i=x_i\oplus x_{i+1}\), \(S=\sum_i y_i\) as an integer. The identity \(S=2\sum_i x_i-2\sum_i x_i x_{i+1}\) shows \(P_1=S/2\bmod2\), since the first Rule 30 parity is \(\sum_i x_i+\sum_i x_i x_{i+1}\bmod2\). This holds pointwise, without assumptions on the law. A phase \(i\) per wall therefore measures the parity: \((-1)^{P_1}=i^S\).

**Symmetric Markov ring.** Allow site-dependent flip probabilities \(0<q_j<1\); the ring law is proportional to \(\prod_j q_j^{y_j}(1-q_j)^{1-y_j}\). Equivalently independent Bernoulli edge bits conditioned on total edge parity even, with one independent fair reference site. Pins cut the ring into edge intervals. In each interval \(I\), if the pinned endpoint values differ by \(e_I\in\{0,1\}\), the edges are independent Bernoulli variables conditioned only on that interval's parity \(e_I\). These conditional blocks are mutually independent. Put
\[
Z_I=\prod_{j\in I}(1-q_j+iq_j),\qquad U_I=\prod_{j\in I}(1-2q_j).
\]
The exact conditional signed bias is
\[
\prod_I\frac{Z_I+(-1)^{e_I}\overline Z_I}{1+(-1)^{e_I}U_I}.
\]
This is real because the number of odd blocks is even. With no pins, use the full ring and \(e_I=0\); one pin gives the same bias. For homogeneous probability \(q\), absolute bias for the best \(k\)-pin transcript can in particular be optimized by a finite dynamic program: maximize the product of the absolute block factors over \(k\) positive lengths summing to \(m\), carrying the single XOR state for the \(e_I\). This is exact because any admissible length-parity tuple is realized by positions and consistent pin values.

**Sharp pin threshold.** With \(m\ge3\), the minimum number of pins to force \(P_1\) is \(\lceil m/2\rceil\) unless \(m=2\bmod4\), when it is \(m/2+1\). Every positive-probability Markov law has full support, so only feasibility matters. A block of length at least three permits two counts of either given parity separated by two, so cannot occur. A block of length two must have odd endpoint difference. Single edges always work. To have only length-two blocks on an even ring would require the number of blocks to be even, since the sum of endpoint differences is zero. If \(m\) is odd one singleton adjusts the parity, and if \(m=2\bmod4\), two singletons adjust it. The same proof applies to transcripts of adaptive pins, which fix the queried positions. Unlike allowing arbitrary affine queries, ordinary pins cannot spend a single query on two separated sites.

**One marked initial parity for free.** On an even ring \(m=2n\), \(P_0\) equals the parity of either alternating edge set. Indeed summing \(x_j=x_0+\sum_{a<j}y_a\bmod2\) leaves precisely one parity class of edge indices. Conditional on \(P_0=e\), multiply the same two block factors for the even and odd edge sets, both at parity \(e\). At \(q=1/2\) the two bias magnitudes when \(m=0\bmod4\) recover the radical sector split of Euler's calculation. Unlike the fair case, for nonfair \(q\) the previously vanishing sector generally has a nonzero oscillatory bias. For odd \(m\), the free reference bit makes \(P_0\) independent of all edges and therefore of \(P_1\).

**Nonlocal affine queries.** After writing each query in the variables \((x_0,y)\), eliminate the one fair reference bit. A feasible transcript leaves some affine equations \(Ay=b\) in the independent Bernoulli edge variables, including the even-total equation. Let their rank be \(h\). Fourier expansion over the \(h\) equations gives the exact signed bias as a ratio, with numerator
\[
\sum_{\lambda\in\mathbb F_2^h}(-1)^{\lambda\cdot b}
\prod_j(1-q_j+i(-1)^{(\lambda A)_j}q_j)
\]
and denominator the same expression with \(i\) replaced by \(1\). In particular if \(q_j\in[\eta,1-\eta]\), the absolute bias is at most
\(\eta^{-h}\prod_j|1-q_j+iq_j|\).
Indeed each term of the normalized numerator has that modulus, and the event probability is at least \(\eta^h\) by solving for pivot coordinates after fixing the others. A transcript of \(k\) queries has \(h\le k+1\), or \(h\le k+2\) if one additionally fixes \(P_0\). This is an exact first-round computation and a simple exponential bound, not a substitute for the deeper-time estimates.

**General positive binary nearest-neighbor ring, without queries.** If \(T_j\) has positive entries and the word weight is \(\prod_j (T_j)_{x_j,x_{j+1}}\), multiply each off-diagonal entry of \(T_j\) by \(i\) to get \(\widetilde T_j\). The bias is \(\operatorname{tr}(\prod_j\widetilde T_j)/\operatorname{tr}(\prod_j T_j)\). Pins replace the cyclic trace by a product of entries with prescribed endpoints. In the homogeneous case, \(\rho(\widetilde T)<\rho(T)\): equality in the Perron triangle inequality would align the entry phases by a diagonal gauge and a common scalar phase; the positive diagonal loops force the scalar phase to be 1, whereas the two-step off-diagonal cycle has phase \(-1\). Thus a homogeneous positive nearest-neighbor law gives exponentially small unpinned bias at the first update even without spin symmetry.

Exhaustive exact replay used integer weights \(2^{m-S}\) (flip probability \(1/3\)), all pin sets and transcripts on ring sizes 3 through 8: all 9,828 conditional biases agreed, with forcing thresholds 2,2,3,4,4,4.

Archive bridges: [Tetrahedral monodromy](https://github.com/eliottcassidy2000/math/commit/935da4da50d37ca7523b21596ac3a03e3d065671) distinguishes a globally closed word from its marginal read; [balanced Smith repair](https://github.com/eliottcassidy2000/math/commit/8adaacef243370e216120b5d1b16e8f6125f111c) trades an entire rotation orbit against a scalar statistic, whereas here the interval factors retain even/odd endpoint distinctions; [phase FIFO](https://github.com/eliottcassidy2000/math/commit/c1523c636196cf1d686247881648b2a7e1c54cfb) uses a lifted seam to translate local crossings into an exact global observable.
