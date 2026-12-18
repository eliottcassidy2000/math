# At a band edge, pair jets recover the weighted dark cycle and all leading mixed jets

Use [Hadamard's exact mixed-jet factorization](./tournament-clock-hidden-mass-mixed-jet-order.md). At a locked band-edge pole λ₀ write μ=±1 for the multiplier. Let Z be the labeled zero phases, a_i=x_(i+1) their nonzero outgoing amplitudes, and X=Σ m_j x_j² over one period. Each consecutive zero gap has positive energy Σ m_j x_j² on its interior, and their sum is X. Write s_i for the first-order spectral coefficient of the singleton mass switch, and b_ij for the second-order spectral coefficient of the pair switch (unit switch sizes). Then
```
  μ b_ij / (s_i s_j) = f_ij (1−f_ij),
```
where f_ij is the clockwise arc energy from i to j divided by X. Thus the singleton and pair jets alone recover the cyclic order up to reversal and every normalized gap energy; no amplitude data or global scale X needs to be provided. The same readings determine all leading mixed jets of larger subsets. They do not identify the full mass vector.

## Gap derivative from the named wave

Normalize the interval solution u to u_i=0,u_(i+1)=1, so at λ₀ it is x/a_i. The open-gap continuant is u_j. Differentiating the recurrence and telescoping its discrete Wronskian gives
```
 u'_j u_(j−1) = − Σ_(i<k<j) m_k u_k².
```
Since u_(j−1)=−a_j/a_i, the gap derivative at λ₀ is X_ij/(a_i a_j), where X_ij is the interior energy. At the wrap, a_(i+p)=μa_i. The squared wave, hence every energy, is periodic because μ²=1. The one-site jet is s_i=−λ₀X/(μa_i²), and Hadamard's formula yields b_ij=λ₀²X_ij(X−X_ij)/(μa_i²a_j²). The displayed normalization follows.

## Exact reconstruction and higher jets

Solve f(1−f)=μ b_ij/(s_i s_j) for the root d_ij≤1/2. This is the shortest-path distance on a cycle of total length 1, with edges the normalized consecutive-gap energies. For three or more zeros, place an edge between i and j if there is no third marked point k with d_ik+d_kj=d_ij. If all actual edge lengths are <1/2, this recovers every edge: the shortest route between adjacent vertices is its direct edge, whereas every nonadjacent pair has a shortest route containing an intermediate marked point. If one actual gap has length ≥1/2 (at most one can), the indecomposable graph is the remaining path, and closing its two endpoints with length 1 minus the sum of the path lengths restores the gap uniquely. The tie at exactly 1/2 works the same way. For two zeros the single distance gives the two gaps up to interchange; a single zero has just one gap.

For any k-observer subset S, take the consecutive arc fractions f₁,…,f_k along its recovered cyclic order. Its leading mixed coefficient c_S satisfies
```
 c_S = μ^(k−1) (product of s_i over i in S) · (product of f_l).
```
The product is invariant under reversing the reconstructed order. Hence at this leading-order level the pair experiment is complete even when the measured interactions involve more than two switches. The conclusion concerns scalar or non-scalar band-edge locking with μ=±1; for |μ|≠1 the energies across the wrap no longer sum to a cut-independent common total.
