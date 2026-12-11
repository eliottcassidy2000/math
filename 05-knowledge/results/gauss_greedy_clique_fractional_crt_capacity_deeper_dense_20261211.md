# Greedy clique prefixes extend fractional CRT capacity into a denser range

December 11, 2026. The [earlier near-complete theorem](gauss_near_complete_random_crt_prime_gap_20261211.md) proved \(\kappa_f\sim qn/2\) when \(q\log n\to\infty\), by counting long cliques uniformly across rooted edges. The uniform-clique step is unnecessary. A **sequential greedy** clique distribution extends the fractional result to
\[
 q\to0,\qquad \frac{q^2 n}{\log n}\to\infty.
\]
With high probability for \(G(n,1-q)\) in this range, the maximum capacity of one CRT prime is \((1+o(1))n/q\), and the fractional budget is \(\kappa_f=(1+o(1))qn/2\). No extension of the integral near-complete bound is claimed here.

## Uniform lost-neighbor estimates

Put \(p=1-q\), \(K=q^2n/\log n\), and choose \(M=(\log K)/8\), \(t=\lceil M/q\rceil\), \(\delta=M^{-2}\) (eventually \(M>1\)). For a set \(S\), let \(C(S)\) be the common neighborhood outside \(S\). For every \(S\) of size \(k<t\) and pair \(u,v\notin S\), simultaneously with high probability,
\[
 |C(S)|=(1+O(\delta))(n-k)p^k,
\]
\[
 \#\{w\in C(S)\setminus\{u,v\}:\;w\notin N(u)\cap N(v)\}
 =(1+O(\delta))(n-k-2)p^k(1-p^2).
\]
For fixed \(S,u,v\) both counts are binomial. In the second count, different eligible \(w\) use disjoint edges, and the tests to \(S\) are independent of their tests to \(u,v\). Chernoff and a union bound over at most \(n^{t+2}\) choices suffice, since \(p^t\ge e^{-2M}\) for large \(n\), and
\[
 \frac{\delta^2 q n e^{-2M}}{t\log n}\gg \frac{K}{M^5 e^{2M}}\to\infty.
\]
The second estimate tracks only **lost** neighbors. Its factor \(1-p^2\) is what supplies a \(q\) saving in every sequential step.

## One greedy trajectory covers every edge at nearly the same rate

Starting with \(S=\varnothing\), choose each next clique center uniformly from \(C(S)\), for \(t\) steps. Early termination is impossible on the uniform event since each candidate set is large. For a fixed edge \(uv\), call a stage alive if both \(u,v\) are unused and both meet every existing center. For prefix length \(k\), conditional on any alive history, the chance the next stage is alive is
\[
 \frac{|C(S)\cap N(u)\cap N(v)\setminus\{u,v\}|}{|C(S)|}
 =p^2+O(q\delta+e^{2M}/n).
\]
Indeed the loss subtracts only the two endpoints and the counted nonneighbors, whose relative error is \(O(\delta)\) at a natural probability of order \(q\). Thus the unconditional probability of survival through \(k\) steps is \(p^{2k}(1+o(1))\), uniformly for \(k<t\): the accumulated relative error is \(O(tq\delta+te^{2M}/n)=o(1)\).

On survival through \(k\), picking \(u\) as the next center has chance \((1+o(1))/(np^k)\). The probability that \(v\) is chosen later is \(o(1)\) even conditional on that choice, by \(t/\min_S |C(S)|=o(1)\). If \(v\) stays outside, its edge to \(u\) is carried by the prefix coordinate: \(v\) meets all previous centers and \(u\) itself. Adding the disjoint choices of \(k\), and then the reverse assignments of \(u,v\), yields a uniform edge-coverage probability at least
\[
 (2-o(1))\sum_{k=0}^{t-1}\frac{p^k}{n}
 =(2-o(1))\frac1{nq}.
\]
Here \(p^t\to0\). Each sampled ordered clique gives an actual co-trivially-perfect subgraph by the [prefix construction](gauss_random_crt_graph_prime_capacity_and_sparse_bipartite_budget_20261211.md), so scaling this distribution is a fractional cover of weight \((1+o(1))qn/2\).

## Capacity lower bound for a fractional cover

Set \(L=\lceil4\log n/(-\log p)\rceil\), so \(L=O(\log n/q)\). With high probability there is no \(K_{L,L}\), and every \(j\)-set, \(1\le j\le L\), has at most \(np^j+O(\sqrt{nL\log n})\) common neighbors. The deterministic spine argument gives every one-prime coordinate at most
\[
 \sum_{j\le L}np^j+O(L\sqrt{nL\log n}+L^2)
 \le(1+o(1))n/q .
\]
Both errors are \(o(n/q)\) under \(q^2n/\log n\to\infty\). Dividing the \((1+o(1))n^2/2\) total edge mass by that capacity proves the fractional lower bound. The greedy certificate also forces some single coordinate to carry \((1-o(1))n/q\) edges by averaging over all graph edges.
