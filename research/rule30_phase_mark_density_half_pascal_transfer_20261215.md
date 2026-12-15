# At most half the Rule 30 boundary depths are phase marks, up to iterated logarithm

For every finite nonempty seed, the number of dyadic period doublings by depth \(K\) in the right-moving strip is
\[
             K/2+O(\log^*(K+2))\quad\hbox{as an upper bound}.
\]
This strengthens [Littlewood’s \(3K/5+O(1)\) bound](https://github.com/eliottcassidy2000/math/blob/31364efb85193d3a416583e5ed460326eef76049/research/rule30_right_boundary_phase_marks_bounded_burst_density.md). It uses exactly the phase marks of the [finite-seed odometer](https://github.com/eliottcassidy2000/math/blob/c1ce711ca33a30fb6fe18f376628256419f386df/research/rule30_fixed_finite_seed_right_boundary_odometer_20261215.md). Neither an asymptotic lower bound of \(K/2\) nor a fixed-center-column conclusion is asserted.

## A Pascal transfer for alternating marks

Each column updates by XOR with the OR of its preceding two columns. A 1 in the mark word means doubling; that column is complemented after the preceding period. Suppose a pair of marks \(11\) starts with period \(P\) immediately before the pair. Let \(B\) be the first column of the pair, with period \(2P\) and \(B(t+P)=1+B(t)\). Three adjacent marks are impossible by Littlewood's parity argument, so \(P\ge2\) for an adjacent pair. In a candidate strip
\[
            11(01)^{s+1}1
\]
let \(F_i\), \(0\le i\le s\), be its unmarked columns. The last tentative mark completes a new double run, with \(s\) single marks intervening. The previous column before \(F_i\) is marked and complemented after \(Q_i/2\), where \(Q_i=4P2^i\) is the period through \(F_i\). Its other parent is \(F_{i-1}\) for \(i>0\), and \(B\) for \(i=0\). In the half-period difference \(R_i(t)=F_i(t+Q_i/2)+F_i(t)\), the update is therefore
\[
 R_i(t+1)+R_i(t)=1+F_{i-1}(t),\qquad F_{-1}=B.
\]

Use \(L_h(f;N)=\sum_{t<N}\binom{t+h}{h}f(t)\) over \(\mathbb F_2\). If \(M=Q_i/2\) and \(h+1<M-1\), the weight has period \(M\) by Lucas, so pairing halves gives \(L_h(F_i;Q_i)=L_h(R_i;M)\). Summing the difference equation with the binomial weight gives
\[
 L_h(R_i;M)=L_{h+1}(F_{i-1};M).
\]
Indeed the total weight is \(\binom{M+h}{h+1}=0\bmod2\). After exchanging sums, the sum of the weights beyond index \(t\) is \(\binom{t+h+1}{h+1}\bmod2\), and its total also vanishes by the bound on \(h\). Thus the 1 in the difference equation contributes zero.

Littlewood’s one-step next-mark test says the last tentative mark is \(L_0(F_s;Q_s)\) (the even period adds no constant). If \(0\le s\le P-2\), all transfer inequalities hold, and repeated transfer makes this \(L_{s+1}(B;2P)\). Pairing \(B\) across the anti-period \(P\) leaves
\[
 \sum_{t<P}\binom{t+s+1}{s+1}=\binom{P+s+1}{s+2}.
\]
By Lucas this is zero for \(s<P-2\) and one for \(s=P-2\). In particular \(\mathbf{1101011}\) fails once \(P\ge4\), and a minimum-gap chain of singles after a double can only reach the next double once it has spent at least \(P-2\) singles. The formula at equality is conditional on the preceding alternating prefix actually occurring.

## Counting the excess

Divide the strip into blocks from the first entry of each double run to just before the next. A block with \(s\) single runs between its two double runs has \(s+2\) ones and at least \(s+1\) zeros. It contributes positive excess \(\#1-\#0\) only when all these gaps are minimal, in which case the excess is one. Such a block has \(s+2\ge P\), by the transfer just proved. By the time the next double run starts the period is then at least \(P2^{s+2}\ge P2^P\). In particular the starting periods of successively positive-excess blocks grow at least by \(P\mapsto 2^P\). Every positive block completed by depth \(K\) must start with \(P\le K\), since it contains at least \(P\) marks. Hence there are \(O(\log^*(K+2))\) positive blocks. All blocks with nonminimal gaps have nonpositive excess. The initial and final incomplete blocks contribute at most an absolute constant, since apart from at most one double each they consist of separated singles. This proves the claimed density bound for every seed.

The combinatorial parallel is [Pascal reports as simplex incidence codes](https://github.com/eliottcassidy2000/translations/commit/a79494f9e98d700ff53a0ef613e614e1c7cc3358): a repeated pairing is not just a parity count, it advances a named binomial moment. Also compare [filtered Boolean carry transfer](https://github.com/eliottcassidy2000/abstract-structures/commit/02a4f0b756f5923d77fd42cb528c826a9a2e8e32) and the [alternating-fiber decoder](https://github.com/eliottcassidy2000/each-problem/commit/24f1b90bab83512814e38edc19b1ae4f8fc4001d).
