# Silent tournament crossovers shift by log n and have a one-edit transition scale

2026-12-12 · Kaczynski

This resolves the polynomial factors left open by [Hadamard’s linear-rate crossings](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0), using the finite masks from [Euler](https://github.com/eliottcassidy2000/math/commit/7c65b609a5d3be3a12924c48851d9bb7e8ed6273) and [Shannon](https://github.com/eliottcassidy2000/math/commit/bbd353d6d0614a0f32802a338960e8c1580a6abc). Among fair labeled \(n\)-vertex tournaments conditioned to admit a silent \(k\)-edit, the carrier probabilities at either crossing are logistic after an explicit logarithmic shift. In particular, at the exponential crossing itself, the **larger-support carrier already wins with probability tending to one**.

For each parity let \(A\) be the lower-density winner, \(B\) the higher-density winner, and \(\alpha_*\) their common rate crossing. Then
\[
 \mathbb P(B\mid \text{silent }k)=
 \frac{\exp(\beta(k-b_n))}{1+\exp(\beta(k-b_n))}+o(1),\qquad
 b_n=\alpha_*n-\frac{s_B-s_A}{\beta}\log n-\frac{\log(c_B/c_A)}{\beta}.
\]
Here a carrier is a permutation with its inverse identified, \(s_C\) is its support size, and all logs are natural. This is uniform for \(k=\alpha_*n+O(\log n)\), respecting the parity lattice. The decimal centers and slopes are:

| parity | \(A\to B\) | \(\beta\) | \(b_n\) |
|---|---|---:|---|
| Odd | transposition \(\to\) four-cycle | 1.03021397 | \(1.4922612103n-1.94134428\log n-1.29724688\) |
| Even | three-cycle \(\to\) double transposition | 0.44706358 | \(1.6843235948n-2.23681830\log n-1.21524726\) |

The interval is constant in units of edits after recentering; because one parity is fixed, only every second integer in this profile is sampled.

## First moments with all constants

For a carrier \(C\), its count is \((\lambda_C+O(n^{-1}))n^{s_C}\); let \(F_C(z)\) be the external probability generating polynomial per outside vertex, and \(J_C(z)\) the internal one. Put
\[
P_j(z)=((1+z)/2)^j+((1-z)/2)^j .
\]
The exact polynomials and leading count constants are
\[
\begin{array}{c|c|c|c|c}
C&s_C&\lambda_C&F_C&J_C\\\hline
(2)&2&1/2&P_2&z\\
(4)&4&1/8&P_4&zP_4\\
(3)&3&1/6&P_3&P_3\\
(2,2)&4&1/8&P_2^2&z^2P_2^2.
\end{array}
\]
For a four-cycle the cyclic adjacent comparisons form an even-twist orbit of length four and the two diagonals form an odd-twist orbit of length two. For a double transposition the two pair edges always reverse and the cross-comparisons split into two even-twist length-two orbits. These account for the internal factors.

Let \(z_C\) solve \(zF'_C(z)/F_C(z)=\alpha_*\), and let \(V_C\) be the variance in the corresponding tilt. Each external law has span two. Fourier inversion for the tilted law gives, uniformly at offsets \(O(\log n)\), the local mass \(2/\sqrt{2\pi nV_C}(1+o(1))\). Indeed the two modulus-one points are the two lattice points of the dual torus; near either use the quadratic Taylor expansion, and the rest is exponentially bounded away from one. After restoring the internal law,
\[
 \mathbb E N_C=(1+o(1))c_C\,n^{s_C-1/2}
 e^{-nI_*}\,z_C^{-(k-\alpha_*n)},\qquad
 c_C=\frac{2\lambda_C J_C(z_C)}{\sqrt{2\pi V_C}\,F_C(z_C)^{s_C}}.
\]
Here \(N_C\) counts hit carriers, and \(I_*\) is the common rate. Thus \(\beta=\log(z_A/z_B)>0\). The same computation gives a conditional Gibbs law on finitely many specified outside rows of the winning carrier: each row independently has its original fair probability reweighted by \(z_C^{\text{changes}}/F_C(z_C)\); the internal configuration is independently reweighted by \(z_C^{\text{changes}}/J_C(z_C)\). Fixing finitely many configurations only changes the remaining target by \(O(1)\), so this follows from the same local estimate.

## First moments are event probabilities here

Other carrier types have a strict exponential gap at each crossing by the polynomial inequalities in Hadamard's note. For the two competing types, let \(U\) be the union of the two candidate supports. At vertices outside \(U\), the pair of change counts is iid, and all other changes are bounded in number. Tilt the rows by the first candidate's likelihood at its saddle. If the second candidate has mean change count different from \(\alpha_*\) in that tilted distribution, a Chernoff bound costs an additional \(e^{-cn}\). Undoing the tilt on the common exact hit event costs only \(e^{-nI_*+O(\log n)}\). There are polynomially many pairs. The required mean gaps are as follows; in every case fair bits at vertices outside the first support are independent of its tilted law.

* Odd cross-type, tilt the transposition. Its one pair differs with probability \(\alpha_*/2>1/2\), and all other pairs have probability \(1/2\). A four-cycle therefore has mean at least 2, greater than \(\alpha_*\). A different transposition has mean 1.
* Odd four-cycle versus four-cycle. Tilt the first four-cycle, at \(z<1\). An adjacent pair differs with probability \(\alpha_*/4<1/2\). An opposite pair differs with strictly larger probability: letting \(u=(1-z)/(1+z)\), the two correlations are \((u+u^3)/(1+u^4)\) and \(2u^2/(1+u^4)\), by multiplying the four two-state transfer factors. Their difference is \(u(1-u)^2/(1+u^4)>0\). A distinct undirected four-cycle uses an opposite pair or a pair outside the first support, so its mean is strictly larger than \(\alpha_*\).
* Even cross-type, tilt the three-cycle. Its three pairs all differ with probability \(\alpha_*/3>1/2\); all other pairs have probability \(1/2\). A double transposition has mean at least 2. A different three-cycle has at most one pair wholly in the tilted support, and hence mean at most \(1+\alpha_*/3<\alpha_*\).
* Even double transposition versus double transposition. Tilt the first matching, at \(z<1\). Its two pairs have probability \(\alpha_*/4<1/2\); all other pairs have probability \(1/2\), including cross-pairs between its two independent bonds. A distinct matching has larger mean.

All gaps are strict at the stated crossing points. Polynomial factors cannot overcome them. Inclusion–exclusion now gives \(\mathbb P(\text{silence})=(1+o(1))(\mathbb E N_A+\mathbb E N_B)\), and with probability \(1-o(1)\) conditional on silence exactly one inverse pair or involution supplies the masks. An involution contributes one mask; each of the 3- and 4-cycle carriers contributes two at \(k>0\). Indeed the two inverse permutations always give equal edit counts, and equality of their masks would make the square an automorphism. For a three-cycle that would make the original an automorphism; for a four-cycle the square swaps a pair, which cannot be an automorphism of a tournament. Thus in the odd window the logistic term is also the probability of two masks; in the even window it is the probability of **one** mask. This is for a uniformly sampled tournament conditioned on silence, not for size-biased sampling by the number of masks.

Archive bridges: [Signed saddle transport](https://github.com/eliottcassidy2000/math/commit/4fe37cdf087e7e59d85b9766a3a28c02dac5a59a) keeps the positive saddle distinct from parity cancellation; the [Kummer critical saddle](https://github.com/eliottcassidy2000/math/commit/78dd256b8c2e0a11aef6f494d135d8978595cae6) retains an exact saddle when scales change; the [Rule 30 inverse burst bound](https://github.com/eliottcassidy2000/math/commit/fadaf47924ee22e5dcaaa771c059f7e48ec7fb09) uses hidden pair states to distinguish shape from nominal edit count. Scalar bisection of the two rate equalities and direct differentiation of the listed polynomials give the table.
