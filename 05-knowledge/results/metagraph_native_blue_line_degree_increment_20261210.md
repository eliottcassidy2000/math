# The blue degree jump along one native metagraph line

Choose a blue incidence of the merged tournament metagraph uniformly, retaining its native opposite incidence (lines are counted with multiplicity and loops have two incidences). Denote the two endpoint tournaments by \(-,+\), their cyclic-triangle counts by \(C_\pm\), and their blue incidence degrees by \(B_\pm\). Put \(n=2m+\epsilon\), \(\epsilon\in\{0,1\}\), and \(D_m=m(m-1)\). Then
\[
 \mathbb E\left|\frac{D_m}{m!}(B_+-B_-)-(C_+-C_-)\right|=O(1).
 \tag{1}
\]
In particular
\[
 \left(\sqrt{2m}(B_-/m!-1),\
       \frac{C_+-C_-}{\sqrt{2m}},\
       \frac{m^{3/2}(B_+-B_-)}{\sqrt2\,m!}\right)
   \ \Longrightarrow\ (Z,G,G),
\]
where \(Z,G\) are independent standard Gaussians. Also
\(\mathbb E|B_+-B_-|/m!\sim2/(\sqrt{\pi}m^{3/2})\).
This is a law along a **native whole-free-bit complement line**, not an edit-cube step, an independently drawn pair of vertices, or the simple graph. Both endpoint degrees have fluctuations of order \(m^{-1/2}\) in factorial units, but their difference across one line is two powers of \(\sqrt m\) smaller.

## 1. Pinned path and the exact first jump

Use the [pair-site notation and Walsh expansion](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a) for the self-converse part of [A000568](https://oeis.org/A000568). Fix the reversing involution and pin its symmetric path with pair order \(1,\dots,m\), choosing every first-half representative to be positive. For each unordered pair of pair labels, the two coordinates \(U_{ij},U_{ji}\) have exactly one nonzero entry, whose sign is fair before conditioning. Let \(T_i\) be the terminal sign used by the blue path, and \(T'_i\) the unused intra-pair sign in odd order (take it zero in even order). At a nonadjacent pair site, native complementation sends \((U_{ij},U_{ji})\) to its negative. At an adjacent pair site \(i,i+1\), conditioning the positive-to-positive path edge forward gives
\[
 (U_{i,i+1},U_{i+1,i})=\big((1+\xi_i)/2,(-1+\xi_i)/2\big),
\]
where the still-free sign \(\xi_i\) negates under the flip. The signs \(T_i\) negate except for \(T_m=1\), which remains fixed. Every unused \(T'_i\) negates.

Write \(S_i=\sum_{j\ne i}U_{ij}=A_i+v_i\), where \(A_i\) is centered and \(v_1=1/2,\ v_m=-1/2,\ v_i=0\) otherwise. Then the second endpoint has row sums \(v_i-A_i\). Define \(d_i=\sum_j U_{ij}^2,\ Q=\sum_i(S_i^2-d_i)\), and \(L_T=\sum_i S_iT_i\). The total \(\sum_i d_i=\binom m2\) does not change. Directly,
\[
 \Delta Q=-2A_1+2A_m,\qquad
 \Delta L_T=-T_1-2A_m,\qquad
 \Delta[-(Q+L_T)]=2A_1+T_1 .
 \tag{2}
\]
Thus the final pair has canceled from the first blue-degree jump.

The triangle jump is exactly \(2A_1+T_1+T'_1\). One short proof uses all \(n\) ordinary signed scores. Decompose the score vector as \(D+S\), where \(D\) is the backbone divergence (one at the first vertex, minus one at the last, zero otherwise), and \(S\) is the contribution of the free arcs. The flip gives \(D-S\). Since cyclic triangles equal \(n(n^2-1)/24\) minus one eighth of the score square sum, the jump is \(\frac12 D\cdot S=S_{\rm first}\) by the anti-involution. At the first vertex every free arc uses a distinct reflection orbit, so this is a sum of \(n-2\) independent fair signs. This recovers the binomial law in the [March blue-line archive](https://github.com/eliottcassidy2000/math/commit/12965f060df81a1fc5bcf025ed010098990c4551) without assuming that only consecutive triples change.

## 2. Pinning is a size bias, not a rare-event loss

Let \(H\) be the count of paths reversed by the fixed involution before forgetting the labeling. Write \(\mathbb P_0\) for the uniform fixed-involution tournament and \(\mathbb P_*\) for conditioning on the particular pinned frame. For any relabel-invariant statistic \(V\) in the fixed-involution model, transitivity on frames and the count \(m!2^m\) of candidate frames give
\[
 \mathbb E_*V=\mathbb E_0[(H/m!)V].
 \tag{3}
\]
This is essential: bounding conditional expectations by dividing by the tiny probability of a fixed successful frame would give no useful tail. Under the pinned law the free signs are still independent. Flipping all of them preserves their joint distribution.

Put \(Y=H/m!-1\). Its homogeneous degree-two term in the original independent bits is exactly \(-(Q+L_T)/D_m\), by the [triangle/blue moment computation](https://github.com/eliottcassidy2000/math/commit/71e90cb4104a4ed40cd3930ec01456edd8af9b10). Retain degrees four and six as well. The sum of squared Walsh norms for degrees at least eight is \(O(m^{-4})\) by the exact two-frame formula, and that remainder is relabel-invariant since projection onto a homogeneous Walsh degree commutes with signed permutations of the original orientation bits. Since \(\mathbb E_0 (H/m!)^2=O(1)\), its pinned \(L^1\) norm is \(O(m^{-2})\) by (3) and Cauchy–Schwarz, the same at either endpoint. We next show that degrees four and six have jumps of this smaller order as well.

## 3. Why pinning affects high layers less

A surviving degree-\(d\) term is a product of pair-site factors on disjoint even runs, with the possible addition of one odd terminal run and its mark. This follows by averaging path representative signs: every chosen endpoint of a step must be hit an even number of times, with the terminal factor counting once. The associated run graphs use distinct pair labels. If \(\delta\in\{0,1\}\) indicates the mark and \(r\) is the number of runs, there are \(d-\delta+r\) labels, \(r\le d/2\), and the coefficient of any fixed pattern embedding is \(O_d((m)_d^{-1})\). Contracting the runs reduces the permutation count by \(d\) in the falling factorial: in the marked case there are \(d-1\) steps and one forced last block.

For a fixed such pattern in the pinned model, expand every factor as a possible constant plus a centered linear factor on its independent site. The only possible constants are on chain edges or the pinned last mark. Odd terms under the flip delete an odd positive number \(j\) of factors, since \(d\) is even. There are \(O_d(m^{d-\delta+r-j})\) embeddings obeying the \(j\) constant constraints: each deleted edge requires consecutive chain labels, and a deleted mark fixes its label to \(m\). The edge constraints form subpaths, so along each such path one root label determines the rest up to a bounded number of choices. For any fixed surviving site support, at most \(O_d(m^z)\) embeddings realize it, where \(z\) is the number of wholly deleted unmarked runs. Every partially surviving run has a fixed label from a surviving site and only bounded choices for deleted subpaths; a wholly deleted marked run is anchored at \(m\). Distinct surviving supports are orthogonal by the independent centered site variables. Consequently the squared \(L^2\) contribution is \(O_d(m^{-d-\delta+r-j+z})\). Each wholly deleted unmarked run costs at least two factors, so \(j-z\ge1\). This gives \(O(m^{-4})\) for degree six and for all degree-four patterns except the two unmarked disjoint wedges.

For the exceptional term, write \(M_w=U_{ij}U_{ik}\) for a wedge centered at \(i\), \(W_i=\sum_{w\text{ at }i}M_w\), and \(W=\sum_i W_i=Q/2\). Up to the factor \(4/(m)_4\), the exceptional term is the sum over unordered vertex-disjoint wedges. The jump of \(W^2\) has pinned \(L^1\) norm \(O(m^2)\): \(\Delta W=O_{L^2}(\sqrt m)\) by (2), while \(W=O_{L^2}(m^{3/2})\) under the pinned law. For the latter bound use (3), the unpinned degree-two hypercontractive fourth-moment bound, and the unpinned second moment of \(Q\).

To compare with the disjoint sum, remove the overlapping-wedge contributions:
- If they share labels but no sites, the union is connected, with at most five labels and four distinct sites. In an odd jump term a positive odd number of sites is deleted to chain constants; the deleted subgraph has to be a forest (it embeds into a chain), and all missing labels are fixed up to bounded choices by the remaining support. The same counting argument gives squared norm \(O(m^{5-1})\) before the \(m^{-4}\) coefficient, hence jump \(O_{L^2}(m^2)\) before it.
- The sum of squares of the individual wedges is \(\sum_i\binom{d_i}{2}\). Its jump is \(O(m^2)\) deterministically because each \(d_i\) changes by at most two, only at chain sites.
- If different wedges share a site and have different centers, the product is zero since \(U_{ij}U_{ji}=0\). At the same center the full sum over distinct pairs sharing one site is exactly \((d_i-2)W_i\): multiply each retained product by the sum of the squares at the other sites and use \(U_{ij}^3=U_{ij}\). Here \(\mathbb E_*|W_i|=O(m)\), and \(\Delta W_i\) is bounded for the interior rows and \(O_{L^1}(\sqrt m)\) at the two end rows by the row-square formula. Using \(|\Delta d_i|\le2\) bounds the sum of these jumps by \(O(m^2)\) in \(L^1\).

After division by \((m)_4\), every omitted piece and the squared approximation have jump \(O_{L^1}(m^{-2})\). Together with the degree-six and higher bounds, (2) now gives
\[
 \mathbb E_*\left|D_m\,\Delta(H/m!)-(C_+-C_- -T'_1)\right|=O(1).
\]

## 4. Independence at the two scales and return to classes

The marginal first-scale normal of \(H\) under the pinned law follows from the uniform fixed-involution CLT and (3), because \(H/m!\to1\) in \(L^2(\mathbb P_0)\). To see independence of the increment, the normalized first-scale variable can be replaced by \(-\sqrt{2m}\,Q/D_m\) with vanishing pinned \(L^1\) error by the original \(L^2\) tail and (3). Delete all sites incident to pair 1 when computing \(Q\), obtaining \(Q^{(-1)}\). The first row contributes \(O_{L^1}(m)\) to \(Q-Q^{(-1)}\). The other contribution is \(2\sum_{i\ge2}U_{i1}S_i^{(-1)}\), where the reduced rows are independent of the removed star. For \(i\ge3\) the factors \(U_{i1}\) are centered and independent across \(i\), so conditioning on the reduced rows bounds the \(L^2\) norm by \(O(m)\); the chain site \(i=2\) costs \(O_{L^1}(\sqrt m)\). The reduced statistic is independent of the entire first-star and first terminal data determining the jump. Its difference from the original vanishes after first-scale normalization. The exact sum-of-signs law for the triangle jump and (1) then give the asserted joint limit and the absolute mean, the latter by bounded normalized second moments of the triangle jump.

Finally, the [class normalization](https://github.com/eliottcassidy2000/math/commit/4d1943bd8cc9d84ea552832b6a666c3fbb11c8ee) gives \(B=H/c\) at an endpoint, with \(c\) the centralizer stabilizer, and fixed-model probability \(O(m^3 2^{-4m})\) for \(c>1\). By (3) and Cauchy–Schwarz this is at most \(O(m^{3/2}2^{-2m})\) on either pinned endpoint. Since \(H/m!,B/m!\le2^m\), the difference even after multiplying by \(D_m\) is exponentially small in \(L^1\). Uniform choices of pinned free bits give exactly the blue incidence measure with its native opposite, which finishes the transfer.

A bit-exact finite check used subset DP for the representative paths at \(m=5,8,10,12\) in both parities and verified (2) on every sampled board. The [compact Moore-host paths](https://github.com/eliottcassidy2000/math/commit/279b49fcd894e63735ce1c0fcb8b19205406b410) motivated measuring native lines rather than cube edits; the [March score-fiber archive](https://github.com/eliottcassidy2000/math/commit/9841a5a4ae5037f57b14d517622e930e4f5da3e4) motivates distinguishing a local readout from full path counts. The estimate is asymptotic, not an identity for the higher-order jump.
