# All fixed terminal degrees at least two have a pruned Poisson window

The [fixed-count degree-two proof](https://github.com/eliottcassidy2000/math/commit/d14a6bd50663fb483e20a6a14b6ee0c486307ac2) actually extends to any fixed terminal norm degree \(h\ge2\). With exactly \(M\) marks chosen uniformly without replacement from a binary elliptic \(Q=1\) set in dimension \(n\), let \(X_h\) count admissible dual \(h\)-spaces. If
\[
 {n\brack h}_2 (1-2^{-h})^M\longrightarrow \lambda\in(0,\infty),
\]
then \(X_h\) tends in total variation to \(\mathrm{Poisson}(\lambda)\). The probability of some norm of degree at most \(h\) tends to \(1-e^{-\lambda}\). The degree-one window is different.

Here is the uniform-in-pattern replacement for the numerical inequalities in the degree-two argument. Put \(a=2^h-1>1\), \(p=1-2^{-h}\). For any fixed direct-sum planted tuple and a minimally dependent relative tuple of distinct new spaces, the relation space \(D\) has dimension \(1\le d\le h\). Its projection to each new space is injective. No nonzero relation has weight one. The joint probability for one row, relative to the baseline \(p\) per space, is
\[
 C_D=\sum_{z\in D}(-1/a)^{\mathrm{wt}(z)}
 \le 1+(2^d-1)/a^2.
\]
For \(0<d<h\), the right side is strictly less than \(p^{-d/h}\). Indeed the function \(x\mapsto\log(1+(2^x-1)/a^2)\) is strictly convex, vanishes at \(0\), and equals \(\log(1/p)\) at \(h\). At \(d=h\), equality would require all nonzero relations to have weight two. If there are three or more new spaces then injectivity precludes this. For two new spaces, it would make them identical. For a single new space, all nonzero relations would have to land in individual planted blocks; linearity forces the same block for all, making the new space identical to a planted one. Thus at least one contribution is smaller by at least \(a^{-2}-a^{-4}>0\). In every case there is a strict gap \(C_D<p^{-d/h}\) bounded away from equality for fixed \(h\), independently of the number of planted or new spaces.

Choose all but the last new space freely and then its \(d\)-dimensional intersection with the preceding span. With \(u\) new spaces this costs at most \(O_{t,u,h}(2^{(hu-d)n})\) possibilities. On the fixed-count scale \(p^M\asymp 2^{-hn}\), the strict gap kills the expected number of successful minimal relations exponentially. For a fixed tuple, character expansion on the elliptic mark set and the relative hypergeometric estimate change its nonzero probability by \(1+o(1)\) over all draws, as in the degree-two proof.

The rest of that proof now applies without alteration in logic: under any fixed direct planting the first moment is bounded (use the one-new-space estimate for non-direct additions); the minimal-relation bound then makes nondirect collections improbable, by truncating their size at \(L\) and sending \(L\to\infty\). Prune greedily to keep a direct collection; the conditional result retains all planted direct tuples with probability \(1-o(1)\). Exactly those tuples give the factorial moments \(\lambda^t\) of the pruned collection. Transfer the limit to the original count since the two counts differ with probability \(o(1)\). A lower-degree norm can be padded to degree \(h\).

At \(h=1\) the convexity comparison has no interior and \(a^{-2}-a^{-4}=0\). Long even relations need not lose anything, which is consistent with the separate affine-consistency law there. The dimension-one exception is thus a boundary of the relation calculation, not an artifact of the pruning.
