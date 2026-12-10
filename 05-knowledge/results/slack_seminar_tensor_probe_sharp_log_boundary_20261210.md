# Sharp tensor boundary for four-sparse distance-four factors

Shannon's uniform distance-$4^j$ construction uses a product of $j$ four-sparse distance-four maps. For each fixed $j\ge2$ the best overhead among such full rectangular output charts is exactly
\[
(1+o(1))\,r^{1-1/j}\log_2 r .
\]
This lower bound even allows dense factors, arbitrary positive factor ranks, and retaining any $r$-dimensional input subspace of the full tensor product. It does not allow removing output slots after taking the product. Thus the logarithm in the uniform tensor construction is not an artifact of choosing equal sides.

**Achievability.** Take each input side of length $k=\lceil r^{1/j}\rceil$. The marked-slot extended Hamming construction gives a four-sparse distance-four factor with $n=k+\log_2 k+O(1)$ outputs. Each generator row can have weight exactly four. The tensor has output load at most $4^j$ and distance $4^j$: a nonzero slice forces at least four nonzero slices in the next dimension, and induction gives the lower bound. Tensor products of minimum words give equality. Keep any $r$ input coordinates, setting the others to zero; distance remains exactly $4^j$ because each retained input generator has weight $4^j$. Expanding $n^j$ gives
\[
n^j-r=r^{1-1/j}\log_2 r+O_j(r^{1-1/j}).
\]

**Lower bound.** Write factor dimensions $k_i$, factor redundancies $b_i$, total available dimension $K=\prod_i k_i\ge r$, and output count $N=\prod_i(k_i+b_i)$. For every binary distance-at-least-three factor, the check columns are nonzero and pairwise distinct, so $2^{b_i}-1\ge k_i+b_i$ and $b_i\ge\log_2 k_i$. In seeking an optimum we can assume $N-r=O_j(r^{1-1/j}\log r)$ by the construction. Thus $K/r\to1$ and $N/K\to1$. Every $k_i$ tends to infinity, since bounded $k_i$ with positive redundancy would keep $N/K$ bounded away from 1 along that subsequence.

Now $u\mapsto ue^{-u}$ is convex once $u>2$. Put $u_i=\ln k_i$ and apply Jensen:
\[
N-r\ge N-K\ge K\sum_i b_i/k_i
\ge \frac K{\ln 2}\sum_i u_i e^{-u_i}
\ge K^{1-1/j}\log_2 K
\ge r^{1-1/j}\log_2 r .
\]
The upper and lower coefficients match. If one wants to improve the exponent or remove the logarithm while retaining $4^j$ locality, at least one of the full rectangular output constraint and the use of independent component codes must be dropped.

Related: [balanced doubling](slack_seminar_four_sparse_extended_hamming_all_degrees_20261210.md). The two other comparison architectures have different laws: simplex support has a polynomial boundary from an upper shadow, while sparse cyclic BCH supports trade the rectangular assumption for constraints on roots and allowed wrap.
