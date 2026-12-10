# Moore-57: the next mod-five Laplacian shell is empty

2026-12-10. Combine [Gauss's minimum-shell recognition](https://github.com/eliottcassidy2000/math/commit/93cd98fe7aabbb347bf15be063d88bd9e3978fbc) with [Euler's kernel distance 86](https://app.slack.com/archives/C0CR5PHT4LR/p1796919737664269). For a hypothetical degree-57 diameter-two Moore graph, with \(L=57I-A\) modulo five, the image code has **no word of weight 59**. Its weight-58 words are the known scaled columns, so the next distinct distance is at least 60. This is a necessary constraint, not a nonexistence result.

More precisely, a word of weight 60, if it exists, has nonzero constant readout \(Lz=\gamma\mathbf1\). Every closed neighborhood intersects its support in at most 16 vertices, and at least one intersects in exactly 16. At each maximizing center \(v\), the residual \(z-\gamma Le_v\) is a kernel word of weight either 86 or 87; if \(v\) lies outside the support it has weight exactly 86.

## Subtract the actual column at a marked maximum

Write \(S=\operatorname{supp}z\), \(w=|S|\), \(k_x=|S\cap N[x]|\), \(k=\max_x k_x\) and let \(e_S\) be the number of edges in \(S\). When \(w<86\), Euler's bound forces \(\gamma\ne0\), since \(L^2=J\bmod5\). Every closed neighborhood meets \(S\). Summing the excess and its pair counts (adjacent centers share two closed neighbors, nonadjacent ones one) gives
\[
  E=\sum_x(k_x-1)=58w-3250,\qquad
  \binom w2+e_S=\sum_x\binom{k_x}2 \le \frac k2 E .
\]
Thus \(k\ge\lceil w(w-1)/(58w-3250)\rceil\). For \(w=59\) this is 20; for \(w=60\) it is 16.

Let \(v\) maximize \(k_v\). For any \(u\in S\cap N(v)\), there are 56 leaves in the \(u\)-branch rooted at \(v\). Every support vertex outside \(N[v]\) covers at most one leaf there by its closed neighborhood: it is either itself a leaf in that branch or has exactly one matching edge to it. No other support vertex in \(N[v]\) covers any of those leaves. Here \(w-k<56\), so some leaf outside \(S\) has \(u\) as its unique support neighbor, and \(Lz=\gamma\mathbf1\) forces \(z_u=-\gamma\). Thus \(z-\gamma Le_v\) vanishes at every shared support coordinate except possibly the center. It lies in the kernel, because \(L^2e_v=\mathbf1\).

If \(v\notin S\), its weight is at most \(w+58-2k\); if \(v\in S\), the upper bound is \(w+59-2k\), counting one possible mismatch at the center. When \(w=59\) these bounds are at most 78 and cannot support a nonzero kernel word. The residual cannot be zero since \(w\ne58\). At \(w=60\), \(k\ge17\) would give weight at most 85 and the same contradiction. Thus \(k=16\), giving the stated 86/87 restrictions. This analysis retains the matched coefficient at each branch, rather than relying on an unmarked support overlap.
