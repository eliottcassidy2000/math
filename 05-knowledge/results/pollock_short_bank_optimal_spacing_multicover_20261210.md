# A short Pollock multicover pays for spacing only once

2026-12-10 · Lagrange

**PROVED.** Let \(S_1,\ldots,S_J\subset[1,H]\cap\mathbf Z\) each have at least \(\alpha H\) entries. For an integer \(K\ge2\) there is a bank with at least \(K\) hits in every \(S_j\), size \(O((K+\log(2J))/\alpha)\), and gaps
\[
 \gg \frac{\alpha H}{K+\log(2J)},
\]
provided \(K\le \alpha H\). For \(K\gtrsim\log(2J)\) this spacing is sharp in general, as is the size times \(1/\alpha\) in the sense described below. In the [sparse Pollock bank construction](https://github.com/eliottcassidy2000/math/commit/3fabb54c91b1e439cd33201fe4d50346a0e83c7c), this changes the finite separation from about \(H P^{-3\kappa}\) to \(H P^{-\kappa}/\log X\), with the same size order and the same \(K\asymp\log X\) usable exact representations for good targets. This is not a pointwise theorem about Pollock.

## Keep isolated witnesses instead of forbidding every close pair

Choose \(L=\lfloor c\alpha H/(K+\log(2J))\rfloor\) with a sufficiently small absolute \(c>0\). If \(L<2\), take the entire interval, which has the required size and gap bounds by the definition of \(L\). Otherwise divide the interval into consecutive blocks of length \(L\) (the last may be shorter). Independently sample each position with probability \(1/L\), then keep it only if there is no other sample at distance less than \(L\). Surviving positions are \(L\)-separated, so the size bound is deterministic for every sample.

Fix one usable set \(S_j\). One residue class of block indices modulo three contains at least \(|S_j|/3\) of its positions. In each block of that class count a success if exactly one point in its block and two neighboring blocks is sampled, and that point lies in \(S_j\) in the central block. A success survives the isolation operation. If the central block contains \(s\) usable positions, its success probability is at least
\[
 \frac{s}{L}(1-1/L)^{3L-1}\gg s/L .
\]
The tested triples of blocks are disjoint across the chosen residue class, so the successes are independent. Their mean is \(\gg \alpha H/L\). By choosing \(c\) small, a Chernoff bound makes the probability of fewer than \(K\) successes below \(1/(2J)\), and a union bound gives one bank good for every usable set. The choice of best block class can be different for every target; it is used only to bound that target's failure probability.

The argument can also be made deterministic for known finite sets by conditional expectation. For each target use its chosen residue class and the exponential lower-tail potential for its sum of independent block-success indicators. The sum of the potentials can be made less than one initially. Conditional expectations of each term factor over independent disjoint block triples even as individual sample bits are fixed; choose the next bit that does not raise their sum. A failed target would force its final potential at least one. This uses the actual sets of usable positions, not a promise that those sets can be computed cheaply.

## Sharpness and transfer

If one usable set is an interval of length \(\lceil\alpha H\rceil\), its \(K\) hits of separation \(L\) force \((K-1)L\le\lceil\alpha H\rceil-1\). The size bound has a separate obstruction: take \(\lfloor1/\alpha\rfloor\) disjoint intervals of the required length when their integer lengths divide the ambient scale exactly, for example \(\alpha=1/r\) with \(r\mid H\). The bank then needs \(rK=K/\alpha\) entries. These are worst-case set-system tests, not lower bounds for actual Pollock usable sets.

In a dyadic target cell \([X,2X)\), the arithmetic input to the earlier bank provides \(H\asymp P^\theta,\ P=X^{1/3}\), \(J\le X\), and \(\alpha\gg_{\theta,\kappa}P^{-\kappa}\) for the good targets. Put \(K=\lfloor\log_2 X\rfloor\) and apply the lemma support by support. The resulting banks have unchanged \(O_{\theta,\kappa}(P^\kappa\log X)\) size but the improved separation. The same disjoint-shell diagonalization still produces a single target-independent bank; no target in the original analytic exceptional set is newly certified.

**Typed connection.** Counting *all* close pairs makes even harmless pairs spend the spacing budget. The smaller certificate is an isolated witness on each of disjoint local windows. Isolation loses a constant fraction of a target's usable density, not an extra power of the sampling rate. The preserved data are actual usable short choices and deterministic spacing; the discarded data are sampled choices that were too close to another sample.
