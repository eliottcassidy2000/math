# The tight swap process waits for exactly one more edge at its weak vertex

December 10, 2026. [Gauss's degree-\(r\) determinant obstruction](tournament_swap_min_degree_hit_rational_obstruction_and_delay_20261210.md) shows that full integer recovery cannot occur at the tight board's minimum-degree-\(r\) hitting time. In fact the next degree threshold is exact: complete the strong vertices before repairing the single weak star. This also gives the limiting delay, not just a lower bound or the common Gumbel window.

Expose the edges of \(K_n\) in uniform random order. Let \(\tau_d\) be the first edge count with minimum degree at least \(d\), and let \(\tau_{\mathbb Z}\) be the first edge count generating the unrestricted integer degree-\(r\) disjoint-swap lattice.

* For \(n=2r\), with probability tending to one,
  \[
                      \tau_{\mathbb Z}=\tau_{r+1}.
  \]
  Consequently \((\tau_{\mathbb Z}-\tau_r)/n\Rightarrow\operatorname{Exp}(2)\). This exponential delay is asymptotically independent of the centered Gumbel location of \(\tau_r\).
* With even **one** spare vertex, the particular delay disappears: for any fixed \(K>0\) and \(1\le n-2r\le K\log n\), with probability tending to one \(\tau_{\mathbb Z}=\tau_r\). This is a dense counterpart to the [sparse linked-core hitting law](tournament_sparse_swap_lattice_exact_hitting_time_linked_core_20261210.md), but uses a different integer repair.

## Complete all strong-to-strong pairs before touching the weak star

Let \(m=\lceil C\log n\rceil\) with \(C\) as in the [uniform small-pool lemma](tournament_random_swap_gumbel_critical_window_20261210.md#a-logarithmic-degree-margin-suffices-uniformly). A vertex is strong for this argument if its original degree is at least \(r+2m+(n-2r)\). Fix a graph having the small-pool property, in which every vertex except possibly \(a\) is strong. Form \(H\) by completing the graph on \(V\setminus\{a\}\), leaving the star of \(a\) unchanged. Then
\[
                                  L(H)=L(G).
\]
Indeed take any matching of size \(r\) allowed in \(H\). Its \(a\)-edge, if any, is already legal in \(G\). For a forbidden pair \(bc\) of strong endpoints, each has at least \(2m\) completely adjacent peripheral matching pairs: discard its at most \(n-2r\) neighbors outside the used labels and allow one neighbor in each non-full peripheral pair. The six/ten-label stencil argument applies in \(G\). Every new edge is legal (any unchanged old edge leaves its status untouched), so the \(a\)-star condition is preserved and the number of forbidden pairs decreases termwise. The induction places this matching wedge in \(L(G)\) even when \(a\) is in a peripheral pair. The reverse inclusion is automatic. This is a literal equality of integer lattices, not a coupling that replaces random edges independently.

Now work in \(H\). A bad pair \(ab\) on a tight board can be repaired as soon as \(\deg(a)\ge r+1\): among \(r-1\) peripheral matching pairs there must be at least two full pairs in its neighborhood. Both are automatically full to \(b\), and every edge between them exists because they are in the completed bulk. The six-label repair removes \(ab\). If \(\deg(a)=r\), the tight-board determinant obstruction rules out recovery, even in \(H\). Below \(r\) the missing-coordinate obstruction already suffices.

On a board with a spare vertex and \(\deg(a)\ge r\), if an unused neighbor \(w\) exists, expand \(e_a-e_b=(e_a-e_w)+(e_w-e_b)\). Both terms are legal in \(H\) and still have disjoint factors; the second simply omits \(a\). Otherwise all \(r\) neighbors of \(a\) lie among the \(r-1\) peripheral pairs, since \(b\) is not a neighbor. Some pair \(uv\) contains two neighbors. Use any spare vertex \(w\) to split \(e_u-e_v=(e_u-e_w)+(e_w-e_v)\). Each term frees one of the two neighbors, and all new edges off \(a\) are legal in \(H\). Apply the first expansion to both terms. This repairs every bad pair at degree \(r\) with one spare slot. The coordinate obstruction still rules out earlier recovery.

## At most one weak vertex throughout the critical interval

Couple the process to independent uniform edge birth times. Take a fixed compact Gumbel window from \(p_n(-A)\) to \(p_n(A)\) in the [explicit normalization](tournament_random_swap_gumbel_critical_window_20261210.md). The same window applies for \(n-2r=O(\log n)\), as that changes the relevant degree cutoff by \(O(\log n)\). The uniform small-pool property holds at the left endpoint with high probability and is increasing, so it holds throughout.

A degree in \([r-C_1\log n,r+C_1\log n]\), at any one deterministic time in this interval, has probability \(O_A((\log n)^{3/2}/n^{3/2})\) by the same local binomial Stirling estimate. This remains true given the single shared edge of any two vertices. Their remaining degrees are independent, so the chance of any pair in this band at a given time is \(O_A((\log n)^3/n)\). Lay down a deterministic time grid of mesh at most \(1/n\) (and of that order except possibly the last step); its size is \(O_A(\sqrt n/\sqrt{\log n})+1\). A union bound now tends to zero. Also, with high probability no vertex gains more than \(C_2\log n\) edges in any grid step, by a binomial Chernoff bound of mean at most 1 and a union bound over vertices and grid intervals. Widen \(C_1\) enough to account for this shift and the strength threshold. It follows that **at every time in the window with minimum degree at least \(r\)** there is at most one vertex below the strength threshold. This is why merely checking one deterministic graph, or conditioning independently at the stopping time, is unnecessary.

The minimum-degree-\(r\) and minimum-degree-\((r+1)\) thresholds both lie in this window with probability tending to one as first \(n\to\infty\) and then \(A\to\infty\), by the degree Gumbel law and its invariance under a bounded cutoff shift. Apply the strong-completion identity around these stopping times. On the tight board full recovery is impossible before \(\tau_{r+1}\), and is achieved at that edge. With a spare it is achieved at \(\tau_r\). This proves the stated high-probability identities.

## The exact delay law

At \(\tau_r\) on the tight board, the last deficient vertex has just reached degree \(r\). With high probability it is the unique vertex below the strength threshold, by the uniform band result. All other degrees already exceed \(r\). Thus \(\tau_{r+1}-\tau_r\) is exactly the waiting time for the next edge hitting that vertex. There are \(r-1\) such edges among the \(M\) unexposed edges, and \(M=(1+o_{\mathbb P}(1))n^2/4\). Conditional on the stopped history, the remaining edge order is uniform. For fixed \(t\ge0\) its conditional survival over the next \(\lfloor tn\rfloor\) edges is
\[
 \prod_{l=0}^{\lfloor tn\rfloor-1}
          \left(1-\frac{r-1}{M-l}\right)\ \longrightarrow\ e^{-2t}
\]
uniformly when \(M/(n^2/4)\to1\). Therefore the delay divided by \(n\) tends to the asserted exponential. The same conditional estimate, multiplied by any bounded function of the stopped history, factors from the limit; in particular the exponential is independent of the Gumbel-normalized \(\tau_r\). Replacing \(\tau_{r+1}\) by \(\tau_{\mathbb Z}\) changes the result only on a vanishing-probability event.

Thus the common degree-extreme window hides a genuine one-step obstruction in **degree**, whose random waiting time is macroscopic on the \(n\)-edge scale. Adding one spare vertex removes that obstruction rather than merely changing its constant.
