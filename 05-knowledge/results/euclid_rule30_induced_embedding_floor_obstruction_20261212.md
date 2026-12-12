# A physical Rule 30 cone forces a factorial gap above the host core floor

2026-12-12. The [factorial path growth of physical Rule 30 folds](https://github.com/eliottcassidy2000/math/blob/33a19e8083073f7f7e6def7d9d2aea6628540afa/05-knowledge/results/euclid_rule30_fold_multiscale_remove_loglog_20261212.md) and [Session 133’s core minimum](session133_fractran_spectrum_refinement_20261101/core_reduction/THEORY.md) imply an embedding obstruction **independent of how many extra vertices are allowed**.

Let \(U\) be any tournament containing the physical fold \(T_t\) induced, and let \(n\) be the number of vertices in its nonsingleton strongly connected components. Write \(g(n)\) for the minimum path count among such cores. Then with \(\theta=1-\log_5 3\),
\[
  \log_2\frac{H(U)}{g(n)}
     \ \ge\ \theta\,t\log_2t-O(t).
\]
In particular, a fixed-factor near-minimum core family cannot contain arbitrarily deep physical folds, even with no upper bound on the core sizes. As a separate statement for the **strong** minimum \(f(n)\), a strong host of order \(n\) with \(H(U)\le C f(n)\) and an induced fold \(T_t\) must satisfy
\[
 n\ \ge\ \frac{3}{\log_2 5}\big(t\log_2 t-O(t)-\log_2 C\big).
\]
The two minima are different: the first is over possibly reducible cores, the second over strong tournaments only. The independent-of-size obstruction is for the first one.

## The core estimate localizes to any strong induced subtournament

For any strong induced subtournament \(V\) of \(U\) with at least three vertices, let \(h=H(V)\) and let \(s\) be the size of its ambient SCC \(W\). All nonsingleton SCCs have normalized weight \(H(W')/3^{|W'|/3}\ge1\) by the core-floor argument. Singleton SCCs contribute multiplicative factor 1 to the original path count and are absent from \(n\). The exact floor of the core satisfies \(g(n)\le \alpha^2 3^{n/3}\) for \(n\ge6\), where \(\alpha=5/3^{4/3}\). So \(H(U)/g(n)\) is at least a fixed positive multiple of the normalized weight of \(W\).

The positive odd-cycle formula implies induced monotonicity \(H(W)\ge h\). The [Moon–Busch strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) gives \(H(W)\ge c_0 5^{s/3}\) for an absolute \(c_0>0\). Thus that normalized weight is bounded below by both \(h/3^{s/3}\) and \(c_0(5/3)^{s/3}\). Their weighted geometric mean, with weights \(\theta,1-\theta\), eliminates \(s\) exactly. Therefore
\[
 H(U)/g(n)\ \ge\ c_1 h^{\,1-\log_5 3}
\]
with an absolute \(c_1>0\) (after enlarging constants to cover the smallest possible core orders). This is useful even when the SCC containing \(V\) is much larger than \(V\).

## Every physical fold has a very large strong induced subfold

Take the even stage \(u=2\lfloor t/2\rfloor\) and its induced \(T_u\). It is strong for an elementary rim reason. The far edge bits give \(-a\to0\to+b\) for all available positive \(a,b\), so 0 reaches the whole right wing and all of it reaches \(+u\) in signed order. The right column \(B_u(1)\) toggles with time and is 0 at even \(u\), giving \(+u\to-1\). The left column \(A_u(2)=0\) for \(u\ge2\), giving \(+2\to-u\). The route \(+u\to-1\to0\to+2\to-u\), omitting the loop when \(u=2\) by taking \(+2\to-u\) directly, connects the right wing back to the leftmost vertex. The left wing is transitive in signed order, so all vertices are mutually reachable. This uses neither a numerical bound on the dyadic return nor a claim about the center sequence.

Now take \(V=T_u\). Its Hamiltonian count obeys \(\log_2 h\ge u\log_2 u-O(u)=t\log_2t-O(t)\). Substituting in the universal SCC estimate proves the independent-of-host-size gap. If instead \(U\) is strong and within \(C\) of the strong minimum, use \(H(U)\ge h\) and \(f(n)\le c_2 5^{n/3}\) directly. This gives the stated minimum host order. Neither bound provides a converse embedding or resolves the exact spectrum.
