# A critical degree deficit erases a whole family of swap coordinates

December 10, 2026. The [Gumbel swap-recovery window](tournament_random_swap_gumbel_critical_window_20261210.md) describes when the whole integral lattice returns. The failure side has a more detailed limit: every absent ambient coordinate comes from one deficient vertex, the families of such coordinates are disjoint, and their logarithmic mass is governed by the largest degree deficit. This is an exact coordinate census, not an assumption that every linear obstruction is coordinatewise.

Take a tight board \(n=2r\), retain edges independently with \(p=p_n(x)\) in the Gumbel notation, and let \(M_n\) be the number of \(r\)-subsets \(S\) for which the coefficient at the ambient wedge \(e_S\) vanishes on **every** allowed perfect-matching wedge. For a vertex \(v\) put \(D_v=r-\deg(v)\) and call it deficient if \(D_v\ge1\). Then with probability tending to one,
\[
              \boxed{\qquad
     M_n=2\sum_{v:D_v\ge1}\binom{r+D_v-1}{D_v-1}.
                         \qquad}
\]
These are coordinate losses over the integers and over every field. At least \(M_n/2\) of them are independent on the full-rank root exterior lattice, so the rank defect over \(\mathbb Q\) is at least \(M_n/2\).

## No multi-vertex Hall obstruction is needed

A degree-\(r\) disjoint swap generator is a perfect matching on the tight board, and its coefficient at \(e_S\) is nonzero exactly when the matching crosses \(S\mid S^c\); in that case the coefficient is \(\pm1\). Thus \(S\) is missing exactly when the bipartite graph across the cut has no perfect matching.

With high probability there is no empty rectangle \(A\times B\) anywhere in the graph with \(A,B\) disjoint, \(|A|+|B|=r+1\), and both sides at least 2. If the smaller side has fixed size \(j\in[2,K]\), its common nonneighbor set is binomial on \(n-j\) trials with probability \((1-p)^j\le1/3\) for large \(n\); it would have to contain \(r+1-j=n/2-O(K)\) vertices. A Chernoff bound beats the \(O_K(n^K)\) possible smaller sets. If both sides exceed a sufficiently large fixed \(K\), their product is at least \(Kn/4\), and the empty-rectangle probability \((1-p)^{Kn/4}\) beats the \(3^n\) choices by a union bound. Hall's criterion therefore shows that a missing coordinate must have an isolated vertex on one side of the cut; the single row or column is the only surviving obstruction.

For fixed \(v\), it is isolated across a balanced cut exactly when the side containing it includes its whole closed neighborhood \(N[v]\). This is possible iff \(D_v\ge1\). There are \(\binom{n-|N[v]|}{r-|N[v]|}=\binom{r+D_v-1}{D_v-1}\) such sides, and equally many complements. These families are disjoint between distinct deficient vertices: with high probability, simultaneously for every two vertices, their closed neighborhoods intersect and their union has more than \(r\) vertices. Indeed the common-neighbor and union counts over the other \(n-2\) labels have means asymptotic to \(n/4\) and \(3n/4\) respectively and both have exponential Chernoff bounds for the two indicated failures. Such two closed neighborhoods cannot lie in opposite sides (they intersect) or the same side (the union is too large). This proves the exact census. Finally fix any anchor \(a\). Exactly one of each complementary missing pair avoids \(a\); the ambient coefficient at such an \(S\) is the corresponding dual coordinate in the anchored basis \(\{\bigwedge_{v\in S}(e_v-e_a)\}\) of the root exterior space. These \(M_n/2\) losses are therefore linearly independent.

## The logarithmic loss law

Write \(\sigma_n=\sqrt{(n-1)p(1-p)}\), \(b_n\) for the normal-maximum centering, and \(s_n=\sigma_n/b_n\). The marked positive deficits
\[
                      \sum_{v:D_v\ge1}\delta_{D_v/s_n}
\]
converge to a Poisson point process on \((0,\infty)\) of intensity \(e^{-x-t}\,dt\). Indeed the calculation for the degree-extreme window, with a cutoff shifted downward by \(t s_n\), gives \(n\Pr(D_v/s_n>t)\to e^{-x-t}\) for each \(t\ge0\). For a fixed number of named vertices, conditioning on their mutual edges leaves independent binomial counts to the outside. The shifts in thresholds are bounded, negligible on scale \(s_n\); taking differences of the tails gives the mixed factorial moments of disjoint mark intervals. This proves the point-process statement and tightness of the maximum, the latter also following by the first-moment bound on the tail \(t>B\).

Let \(T\) be the largest point of this process, with \(T=0\) if there is no point. Then
\[
 \Pr(T\le t)=\exp(-e^{-x-t})\quad(t\ge0),\qquad
 \boxed{\quad
     \frac{\log(1+M_n)}{\tfrac12 s_n\log n}\ \Rightarrow\ T .
 \quad}
\]
In fact for \(d/s_n\to t>0\) bounded, Stirling (or the elementary upper and lower binomial bounds) gives
\(\log\binom{r+d-1}{d-1}\sim\tfrac12 d\log n\). This is uniform on compact mark intervals away from 0, since \(r\asymp n\) and \(s_n\asymp\sqrt{n/\log n}\). Contributions with \(d<\varepsilon s_n\) have logarithmic size \(O(\varepsilon s_n\log n)\). The number of deficient vertices stays tight, so replacing the largest summand by the sum changes its logarithm only by a tight amount. Let \(\varepsilon\downarrow0\). The normalizing scale is asymptotic to \(\sqrt{n\log n}/(4\sqrt2)\).

Consequently a typical failing board in the critical window loses not just one test but a family exponentially large in \(\sqrt{n\log n}\) (with the displayed random exponent). The probability of **no** such coordinate loss tends to the recovery probability, but the formula does not equate the total rank defect with the number of independent missing-coordinate tests.
