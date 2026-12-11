# Rank-free five-cell exclusion to squared radius 0.39000

December 11, 2026. The [shared midpoint budget](hadamard_borsuk_overlap_midpoint_shared_budget_20261211.md) rules out unit chords in one nearest-contact cell on **the entire squared-radius band [0.39000, 0.390055]**, without a spectral-rank or small-tail assumption. Combining with [Riemann's certificate above 0.390055](riemann_borsuk_midpoint_energy_feedback_20261211.md) gives the five-cell cutoff 0.39000. This is not the full four-dimensional Borsuk conjecture; in particular it does not cover all intermediate squared radii.

The integer replay in [the checked-in script](../../04-computation/hadamard_borsuk_midpoint_budget_feedback_20261211.js) takes the option **--wide**. It visits 1,644,655 boxes with 73 strict negative leaves and 822,255 infeasibility leaves. These exhaust the binary tree: twice the leaf count minus one equals the node count. There are zero unresolved leaves. The largest certified negative endpoint is −1 in units of 10⁻⁹. Branches rejected by the angular/leverage feasibility tests do not require the final sign test. Boundaries are included in the box cover. The cutoff uses compactness for each closed cell after unit chords have been ruled out, not compactness as an algorithm for finding a partition.

## The exact continuous price of the shared budget

There is no need to guess the multiplier on the overlap inequality. Write \(v=V_{\min}\), \(h=2(s-1/2)\), \(g=g(V_{\max})\), and \(k=1+\gamma\). With \(t=\tau>0\),
\[
 \ell(k)=\frac{r+kt-\sqrt{(r+kt)^2-4kv}}2 .
\]
The bound after choosing a multiplier is \(b\le a+g(k-1)-h\ell(k)\). If \(g<0\) feasibility already fails. For \(h=0\) use \(k=1\), and for \(v=0\) the charge vanishes. In the interior \(0<v<rt\), set \(w=rt-v\) and \(d(k)=v-t\ell(k)>0\). The characteristic equation rearranges as
\[
 k=\frac{\ell(r-\ell)}{v-t\ell},\qquad
 \ell'(k)=\frac{t\,d(k)^2}{d(k)^2+vw}.
\]
In particular \(d\) decreases to zero; \(\ell\) is increasing and strictly concave. Put \(x=g/h\) when \(h>0\). The unique optimizer is:
- \(k=1\) if \(x\ge\ell'(1)\);
- the limiting \(k\to\infty\) if \(x=0\), giving \(b\le a-hv/t\);
- otherwise \(d=\sqrt{xvw/(t-x)}\), \(\ell=(v-d)/t\), and \(k=\ell(r-\ell)/d\).

At \(v=rt\) one instead uses \(\ell(k)=\min(kt,r)\), so the only finite candidates needed are \(1\) and \(\max(1,r/t)\). For positive interior \(x\), the optimal interior value of \(x(k-1)-\ell(k)\) can also be evaluated without recovering \(k\):
\[
 -v/t-x+\frac{x(v-w)+2\sqrt{x(t-x)vw}}{t^2}.
\]
Both formulas follow directly by substitution. The fixed rational multipliers, not a floating-point optimization, were used in the certified band. The optimizer describes the exact best bound available from this pair of relaxed inequalities; it does not assert sharpness over real contact simplexes.

The mechanism is shared-budget charging: overlap and common-cell angle both see the same midpoint energy. Pricing it once with an optimized multiplier preserves the joint constraint. Treating the two energy terms as freely disposable can leave spurious chords.
