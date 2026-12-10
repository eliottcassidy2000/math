# Tournament weighting collapses the code-10 pentagon to its five vertices

December 10, 2026. In the [uniform optimal-profile law](https://github.com/eliottcassidy2000/math/commit/9d631e150968a70c7b5c9a023212a95cda0a4183), a sampled population spreads uniformly along the five edges. The ensemble obtained by sampling **labeled regular tournaments with their six mask assignments** uniformly, conditioned on attaining the code-10 signed optimum, has a different limit. Its normalized population converges to the **uniform measure on the five vertices**. Interior positions have an explicit entropy cost.

Let \(P\) be the boundary of the [optimal pentagon](tournament_six_mask_code10_optimizer_pentagon_and_even_zero_counts_20261210.md). If \(\mathcal N_n\) is the total number of optimal masked labeled regular boards at odd order \(n\), then
\[
 \lim_{n\to\infty,\ n\text{ odd}} n^{-2}\log_2\mathcal N_n=\frac5{36}.
\]
At speed \(n^2\), the normalized population has base-two large deviation rate
\[
 I(p)=
 \begin{cases}
  \tfrac12(5/18-\|p\|_2^2),&p\in P,\\
  \infty,&p\notin P.
 \end{cases}
\]
In particular on an edge at relative position \(t\) the rate is \(t(1-t)/6\), and is \(1/24\) at its midpoint. This is not a change to the signed maximum: it is a change to how often equally optimal profiles are realized.

## Entropy is the squared population norm

For a fixed optimal profile \(x\), all but \(O(1)\) comparisons of nonzero cross-ray weight are forced after assigning full mask labels. Indeed each deviation pays at least a fixed positive amount and the total deficit is bounded. The [finite-order code-10 certificate](tournament_six_mask_code10_all_odd_orders_pentagonal_certificate_20261210.md) also gives \(Q(x)\ge6x_{\mathrm{outside}}^2\), while the optimal \(Q\) is at most 25; thus at most two vertices lie outside the ten-ray union. Within that union all distinct ray pairs have positive weight, by the same small weight table. All zero-weight cross-ray freedom is consequently \(O(n)\) comparisons. Label assignments and the locations of the \(O(1)\) paid arcs cost only \(2^{O(n)}\) choices (including \(n^{O(1)}\)). The rest are internal ray comparisons, giving the uniform upper bound
\[
 \log_2\#\{\text{optimal boards of profile }x\}
 \le \tfrac12\sum_i x_i^2+O(n).
\]
The polynomial number of population profiles does not affect this exponent.

For the matching lower exponent on a fixed growing support, choose the antipodal signs by the [Pfaffian kernel lift](tournament_antipodal_ray_capacity_lift_pfaffian_kernel_20261210.md). No paid arcs are needed for the profiles constructed below. On each occupied ray the desired internal outdegrees differ from \((m-1)/2\) by a bounded amount independent of \(n\), where \(m\) is the size of the ray.

**Internal counting lemma.** On \(m\) labeled vertices any target outdegree vector within a fixed constant of \((m-1)/2\) and of total \(\binom m2\) has at least
\[
 2^{\binom m2-O(m^{3/2}\sqrt{\log m})}
\]
realizations for large \(m\). Reserve \(h=O(\sqrt{m\log m})\) vertices, with the constant sufficiently large. A uniformly random tournament on the other \(m-h\) vertices has all outdegrees within \(h/4\) of their mean with probability at least \(1/2\), by a binomial tail bound and union bound. Each old vertex can then have its target reached by choosing between zero and \(h\) wins against the reserve. Allocate these row demands across the reserve in consecutive cyclic slots; every reserve vertex sees external outdegree within one of the same mean. The needed inside reserve degrees consequently lie within a fixed constant \(C\) of their own mean \((h-1)/2\) and have total \(\binom h2\). They are realizable for \(h\ge4C\): for a subset of size \(s\le h-2C\) the minimum degree bound implies its sum is at least \(\binom s2\), and for \(s\ge 2C\) the maximum degree bound on the complement implies the same inequality. These cover all \(s\) and give the degree-orientation criterion. Distinct old tournaments give distinct completions. This proves the lemma. Apply it independently in the occupied ray groups to obtain the lower exponent \(\tfrac12\sum_i x_i^2-o(n^2)\).

## Every point of the optimal pentagon has such profiles

For an endpoint, use the exact four-ray optimum from the all-odd-orders theorem. For an edge joining \(p,q\), put \(v=6p,\ w=6q\), both integral. By the cycle symmetry choose a known endpoint profile \(x_n=x_{n\bmod6}+kv\), where \(k=(n-(n\bmod6))/6\), and use
\[
 x_{n,t}=x_{n\bmod6}+(k-t)v+tw,\qquad 0\le t\le k.
\]
The integer remainder profile uses only the rays of \(p\). Compatibility of \(p,q\) means both stationary points have gradient equal to the maximum on every coordinate of that support: the weighted average against \(p\) is maximal, and no individual gradient can exceed it. Thus the bounded-deficit quadratic is unchanged by the substitution, by expanding along \(w-v\). For any fixed relative position in an edge's interior, every occupied population of these profiles grows, and their full score is realizable by the Pfaffian lift. Endpoints themselves use the endpoint construction. This gives the lower bound for every relatively open subinterval, with arbitrary odd orders tending to infinity.

All optimal profiles accumulate on \(P\), since their normalized loss vanishes and the continuous maximizers are exactly \(P\). The upper entropy bound, compactness, and the preceding lower bound give the full rate statement. At each vertex the squared norm is \(5/18\); adjacent vertices differ in a vector of squared norm \(1/3\) (read from the four-ray numerators). Along their segment, the squared norm drops by \(t(1-t)/3\). Hence only vertices maximize the entropy.

Finally this endpoint limit is uniform, not merely supported on the vertices. The signed coordinate permutation with coordinate order \((2,1,3,4,5,0)\) and signs \((+,-,+,+,+,-)\) preserves the code-10 coefficient matrix. Direct substitution shows it permutes the five endpoints transitively. Applying it to the six mask labels is a bijection of the entire optimal masked-tournament ensemble, so all five endpoint neighborhoods have the same limiting probability.

The two ensembles thus distinguish the geometry of the maximizing set from the geometry selected by the number of its realizations: the same five line segments survive in the rate function, but their interiors have vanishing mass under tournament weighting.
