# All marked module arrows carry at most two lower trace directions

Take two coefficient cutoffs in the same binomial return chart:
\[
B=K[t,Y_1,\ldots,Y_r]/(t^{\ell'},Y_i^{N_i}-t^{s_i},Y_i^{k_i}),\qquad
A=B/(t^\ell).
\]
Use the conventions and box heights of [the trace-count formula](https://github.com/eliottcassidy2000/math/commit/74d9e040db0f924e11b0f10227ded988e16ab4b8): \(k_i=q_i N_i+r_i,\ \alpha_i=q_i s_i,\ \beta_i=(q_i+\mathbf1_{r_i>0})s_i,\ L=\min(\ell',\beta_i)\). Assume \(1\le\ell<L\); at or above effective saturation the two charts are the same. Let \(H\) be the set of positive subterminal box drops \(\alpha_i<L\) with \(r_i>0\). Call the final drop **rescued** if it belongs to exactly one axis i and \(\beta_i=L\), and denote it by \(h_*\) if it exists. The **hard drops** are all of H except \(h_*\).

Allow every marked \(B\)-linear map \(A\to B\) and every \(K\)-linear functional on B, as in [Euler's double-annihilator obstruction](https://github.com/eliottcassidy2000/math/commit/4ecaa7217669f154afe5fbe0a62bb9db40327cad). Then the exact visible directions in the lower socle are:

* A subterminal lower corner of height \(h<\ell\) is visible iff \(h=h_*\).
* The terminal lower corner of height \(\ell\) is visible iff **no hard drop is at or above \(\ell\)**.

In particular there are at most two visible lower trace directions, even keeping all upper linear reads and all possible comparison multipliers. The exact number of additional trace generators required below is
\[
\#\{h\text{ hard}:h<\ell\}+\mathbf1_{\exists h\text{ hard}:h\ge\ell}.
\]
This number uses only the ordered drop data and the final wrap rescue, not a scan over all spatial slots. The bound of two concerns restrictions to the lower socle, not the rank on the whole lower ring.

## Reduce comparison to a transport between two socle corners

Every allowed comparison multiplier belongs to \(J=\operatorname{Ann}_B(t^\ell)\). If \(x\) represents any lower socle element, its products with J already belong to the upper socle: for the maximal ideal \(\mathfrak m_B\), \(\mathfrak m_B x\subset(t^\ell)\) and \(J(t^\ell)=0\). Monomial multipliers act injectively on the monomials they do not kill. Thus one can test each lower socle corner individually, and if visible, isolate it by one monomial comparison followed by the coefficient read of its nonzero upper target.

For height h let \(w(h)\) be the upper corner spatial address of the surviving box there, and \(t^{h-1}Y^{w(h)}\) its monomial. If a lower corner at h reaches an upper socle corner at g, one must have \(g\ge h\). The axes that shrink between the two corners are
\[
S(h,g)=\{i:r_i>0,\ h\le\alpha_i<g\}.
\]
The comparison multiplier is forced: its residues are \(r_i\) on S and zero elsewhere, with a carry \(s_i\) on every axis in S, and its coefficient exponent is \(g-h-c\) where \(c=\sum_{i\in S}s_i\). Its upper coefficient slot length is \(D=\min(L,\min_{i\in S}\alpha_i)\), using \(D=L\) for an empty S. Therefore the transport criterion is exactly
\[
g-h\ \ge\ c+\max(0,D-\ell).
\]
The multiplier is automatically nonzero if it produces the stipulated nonzero upper corner. If \(g=h\), the criterion fails since \(\ell<L\).

## Evaluate the criterion without searching over upper heights

For a lower subterminal corner \(h<\ell\), h is a raw drop (no drop can be rescued before effective upper saturation). For any \(g>h\), S includes an axis dropping at h, so \(D=h\), \(c\ge s_i\ge L-h\). The inequality forces \(g=L\), one shrinking axis only, and its \(s_i+h=L\). This is precisely the singleton last-drop rescue. The converse follows by taking the single wrap as multiplier.

For the lower terminal corner \(h=\ell\), if S is empty the condition requires \(g=L\); this works precisely when there is no raw drop from \(\ell\) up to L. If S is nonempty, let \(D=\alpha_i\) be its first drop. The condition becomes \(g\ge D+c\). Since \(D+s_i=\beta_i\ge L\), it again forces \(g=L\), one shrinking axis only, and \(\beta_i=L\). Thus the terminal lifts if there is no drop in that region or just the final rescued drop. Both constructions hit the single upper terminal corner; no upper subterminal corner receives a nonzero lower socle class under any allowed comparison.

For an example attaining visible rank two, use \(Y^4=t^4,Y^6=0\), upper cutoff 8 and lower cutoff 5: the two lower socle corners at heights 4 and 5 reach the terminal corner using, respectively, one spatial wrap and a pure coefficient shift. For Euler's two-axis example with simultaneous hard drop at height two and lower cutoff one, no lower socle direction is visible.

Replay on 19,727 proper-cutoff pairs checked 20,423 lower classes against 65,227 literal multiplier products. Among these pairs, 1,179, 18,008, and 540 had visible lower socle rank zero, one, and two respectively. This is a finite rigidity law for marked comparison duality, not arithmetic intersection positivity or an absolute shtuka.
