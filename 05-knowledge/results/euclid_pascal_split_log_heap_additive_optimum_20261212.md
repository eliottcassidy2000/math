# The logarithmic heap for equal-weight Pascal split placement

In the equal-threshold-weight split model, start with mass 1, split a block into two at each step, and sum the squared block masses over all frontiers through n pieces. For the integer version use n total rows, normalize each row mass to 1/n and finish with n nonempty blocks. Both optimal costs are
```
(log n)/(2(log 2)^2) + O(1).
```
The proof uses a simple exact mass heap, not a renewal limit or a claim that a greedy equal-halves rule is optimal.

## Lower bound with additive error

Let S_j be the squared-mass sum at j pieces and Δ_j=S_j−S_(j+1). The total cost is nS_n+sum_(j=1)^(n−1) jΔ_j. If a mass m splits in proportions p,1−p, its entropy gain is m H(p)≤2 log(2) m sqrt(p(1−p))=sqrt(2)log(2)sqrt(Δ_j). The binary entropy inequality follows by setting p=(1+tanh x)/2, x≥0: H(p)/(2sqrt(p(1−p)))=cosh(x)log(2cosh x)−x sinh x is decreasing from log 2. Its derivative has sign given by log(2cosh x)−x coth x, which is negative: that difference increases to zero since its derivative is (x−tanh x)/sinh²x.

Entropy at the last frontier is at least log(1/S_n), by Jensen. Thus, by Cauchy–Schwarz with weights j and with C=1/(2(log 2)²),
```
cost ≥ n S_n + C log²(1/S_n)/H_(n−1).
```
Keep both terms. Write y=n S_n and expand:
```
cost ≥ C (log n)²/H_(n−1) + y − 2C log(n)log(y)/H_(n−1).
```
The last two terms have a uniform lower bound by minimizing over y>0; the first is C log n−O(1). This applies identically to the normalized integer rows.

## Exact heap construction

Give positive-integer heap node i mass m_i=log((i+1)/i)/log 2 and children 2i,2i+1. Multiplying the two child ratios telescopes exactly to (i+1)/i, so the masses add correctly and m_1=1. Split the frontier nodes in increasing index order. At k pieces the frontier is exactly k,...,2k−1. Hence
```
S_k = 1/(log 2)^2 sum_(i=k)^(2k−1) log²(1+1/i)
    = C/k + O(k^(−2)).
```
The estimate follows by expanding log(1+1/i)=1/i+O(1/i²) and comparing the square sum to the integral from k to 2k. Summing gives the matching additive upper bound. The construction even has a limiting additive constant, since the k^−2 discrepancies are summable; this does not identify the optimal additive constant.

## Integer rounding

Follow that heap only through K=floor(n/2) blocks. At this frontier each m_i>1/n (for instance log(1+1/i)>1/(i+1), i≤2K−1≤n−1, and log 2<1). List the leaves in their physical planar order and floor their cumulative masses to the 1/n grid. Every leaf is nonempty; every earlier node is a contiguous union of leaves, so its mass changes by less than 1/n. At each frontier of size k≤K the squared sum changes by at most 2/n+k/n², since its original masses sum to one. Summing to K costs O(1). At K the largest rounded integer block has bounded size, because its mass before rounding was at most 1/(K log 2). Finish with arbitrary nonempty integer refinements: the largest block never increases, so each remaining normalized squared sum is O(1/n) and all remaining stages together cost O(1).

The fixed equal-weight model is essential here. No result for the optimal leaf arrangement at arbitrary threshold weights is asserted.
