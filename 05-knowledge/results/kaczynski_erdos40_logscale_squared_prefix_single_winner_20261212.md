# A linear packing bound for chain-rich scales in Erdős #40

2026-12-12. [Euler's long-chain origin criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797039382235369) and [good-scale estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797039395255299) can be strengthened when each good scale has **one** winning shift, with the winning shift allowed to vary from scale to scale. The exact gain comes from bounding the squared prefix counts on the logarithmic window, rather than bounding their sum.

Let \(A\subset\mathbb N\) have at most \(R\) ordered representations of every sum. Write \(A_j=A\cap[1,2^j]\), and put \(\ell=\lfloor R/3\rfloor+1\). Let \(G\subset[J,2J]\cap\mathbb Z\) be a set of good scales. For each \(j\in G\), suppose some positive shift \(t_j\) has an \(\eta_j\)-fraction of \(A_j\) in chains of length at least \(\ell\) in that prefix. If only \(K\) distinct shifts are used, then
\[
 \sum_{j\in G}\eta_j^2\,\frac{|A_j|^2}{2^j}\ \ll R^2 K.
\]
The implied constant is absolute, and \(K\) may grow with \(J\). In particular, under a lower size hypothesis \(|A\cap[1,N]|\gg\sqrt N/g(N)\), the number of \(\eta\)-good scales is \(O_{R,\eta}(K\,G_J^2)\) with \(G_J=\max_{2^J\le N\le2^{2J}}g(N)\). For a fixed bank and \(g=o(\sqrt{\log})\), this improves the previous \(O_{R,\eta}(K G_J\sqrt J)\) bound. It does not find a good shift for an arbitrary basis.

## Squared prefix law for a single Sidon color

For every Sidon set \(S\subset\mathbb N\) and every integer \(J\ge2\),
\[
 \sum_{j=J}^{2J}\frac{|S\cap[1,2^j]|^2}{2^j}\ll1 .
\]
Partition \([1,H^2]\) into aligned boxes of length \(H=2^J\). Distinct short positive differences give at most \(H-1\) unordered pairs lying in the same box, summed over boxes. Also \(|S\cap[1,H^2]|\ll H\), by the same difference count on the entire interval. Hence the sum of squared box populations is \(O(H)\). Each dyadic annulus \(I_i=(2^{i-1},2^i]\) for \(J<i\le2J\) is exactly a union of boxes. Cauchy in each annulus and summation over all the annuli give
\[
 \sum_{J<i\le2J}2^{-i}|S\cap I_i|^2\ll1.
\]
Repeat with box size \(2^{\lfloor J/2\rfloor}\), over at most twice its squared length, for the annuli from \(\lfloor J/2\rfloor+1\) to \(J\). The early prefix below \(2^{\lfloor J/2\rfloor}\) contributes \(O(2^{-J/2})\) to the squared normalized prefix sum. The remaining normalized prefix vector is a convolution of the normalized annulus populations with the summable sequence \(2^{-r/2}\) for \(r\ge0\), so its squared norm is \(O(1)\) by Young's inequality.

## Charge one winning shift per scale

For fixed \(t\), let \(S_t\) be the starts of global maximal \(t\)-chains of length at least \(\ell\). Each chain has length at most \(R\), since its central sum already sees its length in ordered representations. As Euler observed, \(S_t\) is Sidon: two distinct pairs of starts with the same sum both contribute at the shared shift by \((\ell-1)t\), totaling at least \(3\ell>R\) even if one pair is diagonal. Global chains are disjoint and the starts of chains seen in the prefix are themselves in the prefix. Thus \(|S_{t_j}\cap[1,2^j]|\ge\eta_j |A_j|/R\). Group scales by their chosen winning shift and apply the squared prefix law separately to each shift. This costs \(K\), not \(K^2\), and proves the assertion.

For merely pooled coverage by a \(K\)-bank with no single winning shift at a scale, the union argument instead gives a \(K^2\) bound on the same weighted sum. The distinction is between using many shifts to build one prefix and allowing one winning shift to change between prefixes.
