# Even cycles of powerful parts: one logarithm and an alternating uniform register

Take (2m\ge4) distinct fixed integer offsets arranged in a cycle. At each vertex let (B_i) be the full sitewise powerful part, and require (B_iB_{i+1}\ge T) on every edge. In natural density the simultaneous tail is

    [½ binom(2m−2,m−1)] · H(½,…,½) · T^(−m/2) log T · (1+o(1)),

where (H) is the joint square-removal Euler factor in [the odd-cycle theorem](https://github.com/eliottcassidy2000/math/blob/9f0485c68d09537df88898f56b7b6493c0ced895/research/hardy-powerful-parts-odd-cycle-joint-tail.md). For a square the leading coefficient is (H), and the rate is (T^{-1}\log T). Unlike odd cycles, the extra logarithm comes from a whole interval of leading log allocations, not a change to the power exponent.

Conditionally on passing all edges, the vertex log shares tend to ((U,1-U,\ldots,U,1-U)) for uniform (U\) on ([0,1]). The common sum (v) of edge log excesses in each edge parity tends to Gamma of shape (2m-1) and rate (1/2). Conditional on (v), the two parity lists divided by (v) are independent uniform (m)-coordinate simplexes. All these edge data are independent of (U). In particular the edge log excesses are not independent, even asymptotically; their two parity sums are equal exactly.

## The alternating null direction gives the constant

For each fixed term of the signed square-removal register (\mathbf r), the carrier (B_i=r_i b_i^2) has weights (b_i^{-2}). Put (x_i=\log(r_i b_i^2)), (L=\log T), (y_i=x_i+x_{i+1}-L). On replacing sums by their log-coordinate integrals the density factor is

    2^(−2m) (∏√rᵢ) exp(−Σxᵢ/2) ∏dxᵢ.
Keep (x_0) and the first (2m-1) edge excesses. Their Jacobian has absolute value one, by solving the recurrence (x_{i+1}=L+y_i-x_i) successively. The final (y_i) is forced by equality of the parity sums. Set both sums to (v), so (\sum x_i=mL+v). For fixed excesses, the admissible (x_0) interval has length (L+O(v+\sum_i\log r_i)): the even coordinates are (x_0+O(v)), odd ones (L-x_0+O(v)), and each is bounded below by \(\log r_i\). For fixed register and excesses, dividing its length by (L) gives 1 and scaling (x_0) by (L) gives uniform mass on ([0,1]).

The face coordinate for the parity whose last slack was free to impose can be replaced by (v), again with absolute Jacobian one. Each parity simplex of total (v) contributes (v^{m-1}/(m-1)!) in these coordinates. Thus the remaining factor is

    2^(−2m) ∫₀∞ e^(−v/2) v^(2m−2)/[(m−1)!]² dv
      = ½ binom(2m−2,m−1).
The same integral with bounded test functions gives the stated conditional decomposition.

## Justification of the discrete approximation

For the global domination use boxes (b_i\le u_i\le b_i+1). They preserve all edge lower bounds and satisfy (b_i^{-2}\le2\int_{b_i}^{b_i+1}u_i^{-2}\,du_i). The admissible interval along (x_0), ignoring the extra lower bounds (\log r_i\ge0), always has length at most (L+O(v)) and is contained in ([-O(v),L+O(v)]). This bounds the entire discrete contribution by (O_m((1+L)T^{-m/2}\prod_i\sqrt{r_i})), uniformly in the register. Moreover (v\) can only increase across such a box, and the individual log coordinates move by at most (2\log2). Thus the portion (v>K) is bounded by the exponential integral tail, and, for (v\le K), the portion with (x_0/L\) within (\varepsilon) of either endpoint (or outside) is bounded by (O_m(\varepsilon+O_K(1/L))) in the normalized integral. These bounds justify removing those portions first.

For fixed register, on (v\le K) and (\varepsilon\le x_0/L\le1-\varepsilon), every (b_i) grows exponentially in (L). The log meshes therefore have uniformly vanishing widths and each exact weight divided by its corresponding box integral tends uniformly to one. The conditions become a fixed, bounded polytope in ((x_0/L,y_0,\ldots,y_{2m-2})) with boundary of measure zero, justifying the integral and bounded continuous tests there. Let (K\) grow and (\varepsilon\) shrink. Finally the absolute half-moment of the signed register, supplied by square removal, permits dominated convergence over it, with total half-moment (H>0).

Compare the [uniform allocation for a single product](https://github.com/eliottcassidy2000/math/blob/e489052ccd16ac9a603b34ed3229e8c22c45e16e/research/weil-erdos367-935-powerful-window-conditional-simplex.md): the cycle constraints reduce the leading simplex to one alternating coordinate, while the overshoots carry a different simplex on each edge parity. This is a natural-density asymptotic, not an upper bound for individual windows or a solution to Erdős #367/#935.
