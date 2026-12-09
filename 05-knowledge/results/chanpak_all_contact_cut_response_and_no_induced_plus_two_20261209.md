# All perspectives on an attachment: the weighted-cut response and the induced +2 obstruction

This studies the fate of a marked old tournament under **every** possible contact word of a newcomer. The relevant observable is neither the old path count nor a list of independent contact gains. It is a weighted directed cut function on the old tournament.

## 1. Exact response

Let \(H(T)\) count directed Hamiltonian paths, including the empty path when needed. For \(i\ne j\), let \(M_{ij}\) count ordered covers of \(V(T)\) by two nonempty vertex-disjoint directed paths, the first ending at \(i\) and the second starting at \(j\). Let \(S\) be the old vertices beaten by the new vertex \(v\), with indicators \(a_i\). Then
\[
H(T+v)-H(T)=\sum_{\substack{i\to j\text{ in }T\\i\in S,\ j\notin S}} w_{ij},
\qquad w_{ij}=M_{ij}+M_{ji}.
\]
Proof: paths with \(v\) inside contribute \(\sum M_{ij}(1-a_i)a_j\). Paths with \(v\) at either end contribute \(H(T)+\sum_i a_i(A_i-B_i)\), where \(A_i,B_i\) count old spanning paths starting and ending at \(i\). Along each old spanning path the difference of endpoint bits telescopes over its arcs. The number of old spanning paths containing \(i\to j\) is exactly \(M_{ij}\), by splitting or concatenating at that arc. Thus the endpoint correction is \(\sum_{i\to j}M_{ij}(a_i-a_j)\). Combining the two orientations gives the displayed formula. This is compatible with the [Rédei–Berge expansion](https://arxiv.org/abs/2307.05569); related endpoint-splitting methods occur in [work on directed paths in tournaments](https://doi.org/10.1016/j.dam.2019.09.005).

Every weight is even: the path count of a tournament is odd, and evaluating the gain function \(f\) on \(\{i\},\{j\},\{i,j\}\) gives the exact second comparison
\[
w_{ij}=f(\{i\})+f(\{j\})-f(\{i,j\}).
\]
The singleton probes recover weighted outdegrees, the named two-contact probes recover all symmetric weights, and together they reconstruct the full cut response on every contact word. In particular the mixed interactions are not optional data.

## 2. Every pair sees the rest of the board

In fact
\[
w_{ij}\ge 2H(T-\{i,j\}).
\]
Take a directed spanning path \(p_1,\dots,p_m\) of the complementary board. At a split between \(p_t,p_{t+1}\), ending the first path at \(i\) and starting the second at \(j\) is legal when \(p_t\to i\) and \(j\to p_{t+1}\), interpreting missing endpoint conditions as automatic. Put \(\alpha_t=[p_t\to i]\), \(\beta_t=[p_t\to j]\), pad both at \(t=0\) with 1 and at \(t=m+1\) with 0. The two legal split counts are the \(1\to0\) transitions in the two alternating strings \(\alpha_0,\beta_1,\alpha_2,\ldots\) and \(\beta_0,\alpha_1,\beta_2,\ldots\). Each string has at least one. Different complementary paths generate disjoint witnesses because the concatenation of the remaining pieces recovers the old complementary path. This proves the bound, including empty complementary board.

So induced extension never decreases \(H\). Equality at one attachment holds iff \(S\) has no outgoing cut arc, i.e. the new vertex lies at a strong-component boundary and closes no cycle. Equality for an arbitrary induced extension holds iff the added vertices are all singleton strong components of the final board: a cycle containing an added vertex would first appear at some attachment and raise the count. In addition, any nonzero gain \(d\) requires deleting two crossing endpoints to leave a board of path count at most \(d/2\). In particular gains \(2\) and \(4\) require a pair-deletion to a transitive board.

## 3. Complete classification of gain two by induced attachment

Suppose the gain is 2. There is exactly one outgoing cut arc \(a\to b\), with \(a\in S,\ b\in R=V\setminus S\), and its weight is 2. Every other edge across the cut points from \(R\) to \(S\). The lower bound implies \(T-\{a,b\}\) has path count one and is transitive. The latter equivalence follows from the odd-cycle expansion: any cyclic triangle contributes at least two additional paths in the count. Write \(R'=R-\{b\}\), \(S'=S-\{a\}\), in their transitive orders.

In \(M_{ab}\), a prefix ending at \(a\) and a suffix starting at \(b\) cannot use the unique reverse cross-edge \(a\to b\) internally. Both paths therefore consist of an \(R\)-run and then an \(S\)-run, allowing empty portions. The count factors:
\[
M_{ab}=\left(1+\sum_{\substack{s\in S'\\s\to a}}2^{\operatorname{pos}_{S'}(s)-1}\right)
\left(1+\sum_{\substack{r\in R'\\b\to r}}2^{|R'|-\operatorname{pos}_{R'}(r)}\right).
\]
The first factor chooses the latest \(S'\)-site in the prefix, the second chooses the earliest \(R'\)-site in the suffix. In \(M_{ba}\), the prefix ending at \(b\) must contain all of \(R'\) and none of \(S'\); the suffix starting at \(a\) must contain all of \(S'\) and no \(R'\). This contributes one iff the last \(R'\) beats \(b\) and \(a\) beats the first \(S'\), with empty-side conditions vacuous.

If the product is 1, \(a\) is a source of \(S\) and \(b\) a sink of \(R\). Then \(M_{ba}=1\) and the old board is transitive in order \(R',a,b,S'\). If the product is 2, one side is defect-free and on the other side there is exactly one defect: \(a\) loses only to the first \(S'\)-site, or \(b\) beats only the last \(R'\)-site. Then \(M_{ba}=0\); respectively \(a,b,\mathrm{first}(S')\) or \(a,b,\mathrm{last}(R')\) is a directed triangle, and all remaining sites are in transitive pieces before or after it. The old path count is 3. These shapes also provide the corresponding gains from 1 and 3 (for the source case a board of order at least two is needed). Subset dynamic programming on every labeled core of order 2 through 5 and all its attachments independently confirmed that only 1 and 3 occur as bases of a gain 2.

**Corollary: If \(T\) is an induced subtournament of \(U\) and \(H(T)\ge5\), then \(H(U)\ne H(T)+2\).** Insert added vertices in any order. The counts never fall; if a positive change occurs, the first one cannot be a gain 2, so total gain cannot be 2. Thus the old 23-to-25 matching cannot be made by adding even arbitrarily many vertices and preserving all old comparisons. An exact unit step needs a replacement, a flip, or another comparison-changing move, not a more complicated pure attachment.

This is not an obstruction to Chan–Pak's spectrum: both heights can be realized on unrelated boards. It is an obstruction on the **relation between the two boards**. The natural subsequent search is therefore over weighted cut responses jointly with named arc changes, not over heights alone.
