# Sharp probabilistic stabilization of both finite Walsh spectral tails

Final pass of the ordered circular traversal. Combine [the exact factor-four exponential separation](nemenyi-stable-low-high-walsh-factor-four-asymptotic.md) with [the sharp high-end vertex saddle](nemenyi-stable-walsh-typical-vertex-saddle.md). Let m_k(n) be the kth Walsh multiplicity in the multiplicity-weighted tournament arc-flip quotient on n vertices, N=binom(n,2), k_max=N−floor(n/2). Let L_k be the stable low coefficient, H_{2k} and H_{2k−1} the stable top-minus-k coefficients on even and odd n respectively.

For every fixed η>0:
- Low: m_k(n)/L_k→0 if n≤(2−η)k/log k, and →1 if n≥(2+η)k/log k.
- High: m_{k_max−k}(n)/H_{2k−(n mod2)}→0 if n≤(4−η)k/log k, and →1 if n≥(4+η)k/log k.

The high statement is taken only when the index is nonnegative (otherwise the multiplicity is zero). Thus the two tails have a sharp factor-two typical vertex budget, in addition to their factor-four exponential multiplicity separation. Exact stabilization occurs much later, at the maximum possible supports; the thresholds here describe the fraction of stable mass, not equality of every coefficient.

## Low-end vertex saddle

For a uniform stable ordinary orientation-sign-trivial support of k edges with isolates omitted, let V be its vertex number. We show V log k/k→2 in probability. Let f(k)=k log k−2k log log k+(log2−1)k. The previous two-end theorem gives log L_k=f(k)+o(k). For connected k-edge supports on v vertices, the canonical spanning tree estimate gives a uniform compact-saddle profile
\[
\log L_{k,v}^{conn}\le f(k)+k(2\log(\kappa/2)-\kappa+2)+o(k),
\quad \kappa=v\log k/k.
\]
The bracket has a unique maximum zero at κ=2. Uniformly outside compact κ, the coarse bound gives log L_{k,v}^{conn}≤f(k)+Ck−v log k/2. This follows from the earlier spanning-tree expression 2logκ−κ+O(1), using 2logκ−κ≤C'−κ/2; for v≤2√k the unrestricted count is only O(k), so the same inequality holds for large k.

Positive-cost connected components have at least two edges, and their possible partitions are subexponential in k. Using the monotonicity of f(j)/j, any partition whose largest part is ≤(1−γ)k has exponential deficit ≥−log(1−γ) times k asymptotically, compared with the lower count. Thus one giant connected component carries 1−o_P(1) of all edges. Its own strict profile forces vertex/edge saddle at κ=2.

For the remaining components of total edge cost t≤γk and vertex count v_r, split small costs j≤√k from larger. Small types have log count ≤j log j+O(j), losing at least .4j log k−O(j) relative to budget j f(k)/k; v≤j+1≤1.5j, so the penalty is at least a fixed positive multiple of v log k. Large types use the uniform profile penalty −v log j/2≤−v log k/4. Summing and using monotonicity of f(j)/j, their total cost upper is t f(k)/k+Ct−v_r log k/4 (weakening the small contribution if needed). Enumerating large-component vertex profiles costs exp(o(k)); small components were already summed over. Therefore v_r≥η k/log k has exponential deficit for sufficiently small γ. The giant alone carries the sharply concentrated vertex count, proving V log k/k→2.

## Transport to finite tournament size

For low degree the stable support classes are exactly the finite n support classes whose nonisolated order is ≤n; append isolated vertices uniquely. Thus the normalized multiplicity is the cumulative distribution of V at n. The sharp threshold follows from the saddle.

For the high end, remove matching components from the complement support. Its remaining defect is δ=2k−(n mod2), and its remaining order has the correct parity automatically because v≡δ mod2. Consequently it can be uniquely padded by matching edges to order n if and only if that order is ≤n. The optional single isolate shifts the count by at most one. The previous high-end vertex theorem gives remaining order (2+o_P(1))δ/logδ=(4+o_P(1))k/log k. This proves both high thresholds.

In the intermediate regime n~a k/log k, 2<a<4, the low coefficient already sees almost all its stable mass but the high coefficient still misses almost all of its much larger stable mass. The stable factor-four comparison therefore cannot be mechanically substituted into a finite-n endpoint comparison. This is a structural prediction for when the two spectral tails become readable as n grows.

Three archive links: [typical repair stratified by support](https://github.com/eliottcassidy2000/math/commit/c2cfdcc83341ad0b6d68be537c42e6d0ede134b4), [March OU spectral walk](https://github.com/eliottcassidy2000/math/commit/25080d8c49e5819ad172512b1cf89f09ce6ffb5a), [tournament rooted enumeration](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3). The resulting factor-two/factor-four correspondence is a stable Walsh spectral law, not a proof of Collatz, Andrica, or other open conjectures.
