# Short Pollock banks force expansion of many-target exceptional residuals

December 10, 2026. The [sparse Sidon Pollock bank](https://github.com/eliottcassidy2000/math/commit/f190e6b10f72397845e97e6a38c395337911bc89) makes two missed targets share at most one exceptional residual. A higher-order version forces a substantially larger expansion whenever many targets miss every short choice. It does not establish a pointwise representation for any previously exceptional target.

## A growing order compatible with the sparse bank

Keep the isolated-bin construction from the earlier note. In a new short shell let \(L\) be the least actual bin length before testing and let \(M\) be a deterministic upper bound on the number of earlier retained sites plus currently sampled bins. Thus \(L=H^{1-o(1)}\), \(M=H^{o(1)}\) at short scale \(H\). Let
\[
 h=\left\lfloor\frac{\log L}{4\log(M+1)}\right\rfloor .
\]
In particular \(h\to\infty\) as shells grow. Simultaneously forbid all nontrivial equal-length sum relations of order at most \(h\) with at least one **uncanceled** current site. There are at most \(h M^{2h}\) pairs of ordered multisets to test. Condition on all samples except one current site with nonzero net coefficient; the tetrahedral polynomial is strictly increasing on the positive indices so there is at most one bad value in its bin. Therefore the aggregate failure probability is at most \(hM^{2h}/L\le h/\sqrt L=o(1)\); \(h=O(\log L)\). The covering criterion still fails with probability at most \(1/4\) in the earlier construction, and isolation only deletes sites. Choose deterministic successful draws in each shell. This keeps sparsity, gaps, and the original deletion budget. In a single current shell every subset of the \(k\) retained actual values is a \(B_j\)-set for all \(j\le h\), meaning that its \(j\)-term sums with repetitions are distinct up to permutation. The added tests also exclude bounded mixed-shell identities with an uncanceled newest site, at that shell's order.

## The many-target inequality

Fix one long-index support as in the Sidon argument. Let \(E\) be its exceptional four-term residual set, \(B\) a common set of \(k\ge1\) short tetrahedral values from one shell, and \(X\) a set of \(m\ge1\) targets which miss **all** these \(k\) choices. Then \(X-B\subseteq E\). For every \(1\le j\le h\),
\[
 |E|\ \ge\ m^{1-1/j}\binom{k+j-1}{j}^{1/j}.
\]
Indeed put \(K=|X-B|/m\). [Plünnecke's minimal-growth subset estimate](https://arxiv.org/abs/1101.2532) gives some nonempty \(X'\subseteq X\) with \(|X'-jB|\le K^j|X'|\). At any one member of \(X'\), the translate of \(jB\) inside that sumset already has \(\binom{k+j-1}{j}\) members. Consequently \(K^jm\ge\binom{k+j-1}{j}\). This proof needs no assumption on the geometry of \(X\) or on independence of the exception events.

In particular, if \(j=\max(1,\lceil\log m\rceil)\le h\) (natural logarithms), then by \(\binom{k+j-1}{j}\ge k^j/j^j\) one obtains
\[
 |E|\ \ge\ \frac{mk}{e\,\max(1,\lceil\log m\rceil)}.
\]
Equivalently, for any chosen \(j\ge2\), a measured exceptional budget \(e_0=|E|\) can support at most
\[
 m\le \left(\frac{e_0^{\,j}}{\binom{k+j-1}{j}}\right)^{1/(j-1)}
\]
completely missed targets in a common cell. Use the strongest of these estimates and the earlier pairwise bound; for two targets the pairwise bound can be sharper. The higher-order bound is useful when the number of targets is larger than the number of short choices, where a bound saturating at order \(k^2\) stops improving.

There is a built-in warning against treating all translates as independent. If \(\ell+1\le h\), the abstract example \(X=-\ell B\) and \(E=-(\ell+1)B\) has exact quotient
\[
 |E|/|X|=(k+\ell)/(\ell+1),
\]
as counted by multisets. It is an additive model of overlap, not asserted to be an arithmetic exception set. The theorem requires **the same** short set \(B\) for every target and **the same** long support. It does not turn target-dependent lists of partially failed shifts into a common Minkowski sum.
