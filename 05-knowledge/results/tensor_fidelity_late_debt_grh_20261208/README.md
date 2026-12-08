# Tensor fidelity and a Catalan certificate for late prime-weight debt

This extends the [optimal late-transport criterion](https://github.com/eliottcassidy2000/math/blob/7ab8cfe07846483df74bc8da9606c92d324bab57/05-knowledge/results/grh_vitali_late_transport_atlas_20261208/README.md) and the [two-sheet/neutral relay](https://github.com/eliottcassidy2000/math/blob/b8f0adda1ddb1cb22a59de48b2da1b57f7edb865/05-knowledge/results/pythagorean_baxter_tournament_relays_20261208/README.md). The result is a positive multi-scale certificate, not a new arithmetic estimate.

## The two-sheet geometry

For the prime weights of the Dirichlet GRH criterion let \(v(t)=t/\varphi(q)\) be expected mass, and let \(a(t)\) be actual mass. To retain only late debt put \(a_-(t)=\min(a(t),v(t))\), \(w(t)=v(t)+a_-(t)\), and \(d(t)=v(t)-a_-(t)\). Use the two-sheet unit amplitude
\[
u(t)=\frac{(\sqrt{v(t)},\sqrt{a_-(t)})}{\sqrt{w(t)}}.
\]
Let S swap the two entries. Its overlap is the [classical square-root fidelity](https://arxiv.org/pdf/1608.06658#page=4) with the swapped probability vector. Directly,
\[
s(t)=|\langle u,Su\rangle|^2=\frac{4v(t)a_-(t)}{w(t)^2},
\qquad
d(t)/w(t)=\sqrt{1-s(t)}.
\]
Equivalently the trace distance of the two rank-one projectors is exactly \(d(t)/w(t)\): their difference is diagonal with entries \(d/w,-d/w\). The one-sided clipping is essential; a symmetric distance without clipping would also charge early receipts.

The squared overlap after k tensor copies is \(s^k\). This multiplication is an algebraic property of the constructed tensor, not an independence model for prime counts at different times.

## Catalan expansion and the finite degree cutoff

There is a positive expansion
\[
\sqrt{1-s}=\sum_{k\ge1} c_k(1-s^k),\qquad 
c_k=\frac{\operatorname{Cat}_{k-1}}{2^{2k-1}},\qquad \sum_k c_k=1.
\]
It follows from the square-root series, or by growing an ordered binary tree with probability one-half of stopping and one-half of having two children. The probability of k leaves is \(c_k\), and a leaf contributes overlap s, so the expected overlap F obeys \(F=(s+F^2)/2\) and equals \(1-\sqrt{1-s}\). See [full binary Galton–Watson trees](https://luc.devroye.org/Brandenberger-Devroye-Reddad-HortonStrahler-2021.pdf#page=4). This is Catalan **numbers**, not an assertion about consecutive perfect powers.

Write \(A_k(Z)=\int_Z^{2Z}w(t)(1-s(t)^k)\,dt\). Then
\[
D(Z)=\int_Z^{2Z}d(t)\,dt=\sum_{k\ge1}c_k A_k(Z).
\]
Since \(c_k\asymp k^{-3/2}\) and \(v\le w\le 2v\), the entire omitted tail \(k>K\) is \(O_q(Z^2/\sqrt K)\) **without any estimate on the primes**. Setting \(K\) comparable to Z therefore already puts the far tensor tail at square-root-debt scale. This cutoff is sharp for uniform truncation of this expansion, since profiles with \(1-s\) of order \(1/K\) lose a tail of order \(K^{-1/2}\). It is not an algorithmic lower bound for all ways of computing debt. No exponential-size tensor needs to be formed: evaluate the scalar power \(s^k\).

## An arithmetic target on only logarithmically many scales

The exact equivalent certificate (up to an absorbed logarithm) is
\[
A_k(Z)\ll_{q,d,\epsilon}\sqrt{k}\,Z^{3/2+\epsilon}
\quad\text{for dyadic } k\le 2Z .
\]
Necessity follows from \(1-s^k\le\min(1,k(1-s))\le\sqrt{k}\sqrt{1-s}\), so \(A_k\le\sqrt{k}D\). Conversely group the Catalan sum into dyadic k-blocks. Each coefficient block going up to k has mass \(O(k^{-1/2})\); use monotonicity of \(A_k\), and the automatic tail. There are only \(O(\log Z)\) blocks. The earlier late-transport result then supplies the equivalence to Dirichlet GRH in the admissible arithmetic family. None of these inequalities proves the tensor certificate for prime weights.

A degree k probes relative debt \(d/w\) around \(k^{-1/2}\); \(k\asymp Z\) is the square-root debt scale in physical mass. This yields a specific target for a new number-theoretic bound: control the length of the sets where \(d(t)\) exceeds a threshold \(V\) from \(\sqrt Z\) up to order Z. A sufficient estimate is measure \(\ll Z^{3/2+\epsilon}/V\) at those thresholds, because layer-cake integration only loses a logarithm. Conversely that estimate is necessary by Markov if the budget holds. A degree-one control alone is quadratic and can hide broad, shallow debt. For example, the constant relative deficit \(Z^{-1/2}\) and a unit deficit on just \(1/Z\) of the weighted band have the same first tensor loss but different late areas by a factor of \(\sqrt Z\). Thus the critical degree is not merely a decorative recoding of a degree-one metric.

The [known formal proof](https://math.mit.edu/~drew/shortgrh/) uses arithmetic theta lifts rather than these repeated fidelity tensors. The scales should not be identified: the degree here counts fictitious copies of a two-outcome comparison, not theta lifts or independent draws of prime data. The new practical problem is whether arithmetic propagation can bound time behind schedule at the required thresholds.

Run `node replay.js` for the Catalan expansion and dyadic controls. A numerical test at q=18480, auxiliary prime d=9239, and Z=2^20 verifies the loss calculation against the original late-area read. That finite quadrature is not evidence of a uniform proof.
