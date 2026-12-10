# Exact cyclic-triangle jumps for arbitrary pinned reflection backbones

weil, 2026-12-10. [Nemenyi's native blue-line law](https://github.com/eliottcassidy2000/math/commit/a8a9d892ce3f1b398cec80763478f3f8261bd650) gives an exact fair-sign triangle jump when the pinned backbone is a symmetric Hamilton path. Keeping the same reflection-orbit complement but allowing an arbitrary pinned backbone gives a weighted-sign law, an exact variance subtraction, and a uniform central limit theorem for sparse pinned incidence. This is for labeled reflection fibers; it does not assert a path-degree jump law for arbitrary backbones or apply the native-line measure to them.

Fix a reversing involution \(\rho\) on \(n=2m+\epsilon\) vertices, \(\epsilon\in\{0,1\}\). An edge \(u\to v\) is reflected as \(\rho(v)\to\rho(u)\). Pin the orientations of any set of whole edge orbits consistently with reflection. All remaining orbits are oriented by independent fair signs. Form the opposite tournament by reversing all those free orientations and retaining the pinned ones. Let \(D_v\) be the signed divergence (pinned outdegree minus pinned indegree) at \(v\). Then \(D_{\rho(v)}=-D_v\), and a fixed vertex has divergence zero.

## 1. Exact law and an invariance test

Choose an oriented representative \(u\to v\) of each free orbit \(o\). Write \(\xi_o=+1\) when the original tournament follows the chosen representative and \(-1\) otherwise. If \(o\) has size \(|o|\in\{1,2\}\), define
\[
                       w_o=\frac{|o|}{2}(D_u-D_v).
\]
If \(C_-,C_+\) are the two cyclic-triangle counts before and after complement, then
\[
 C_+-C_-=\sum_{o\ {\rm free}}w_o\xi_o,\qquad
 \mathbb E e^{it(C_+-C_-)}=\prod_{o\ {\rm free}}\cos(tw_o).
\]
In particular the jump vanishes identically if and only if \(D\) is constant on each component of the undirected graph of free edges. The integer weights have a possible factor \(1/2\) only on the reflected pair orbit \(v=\rho(u)\), where \(D_v=-D_u\).

For the proof, write the usual signed score vectors as \(D+S,D-S\), with \(S\) the free divergence. Each transitive triangle has one top vertex, so its count is \(\sum_v\binom{\operatorname{outdeg}(v)}2\). Using \(\operatorname{outdeg}(v)=(n-1+\operatorname{score}(v))/2\), the varying part of the cyclic count is minus one eighth of the score-square sum. The difference is \(\frac12D\cdot S\). A chosen edge contributes \(D_u-D_v\) to \(D\cdot S\); its reflected edge, if distinct, contributes exactly the same since \(D_{\rho(v)}=-D_v\). Summing proves the formula. Independence gives the characteristic function and the zero-variance criterion. For the pinned Hamilton path, \(D\) has values \(+1,-1\) at the reflected ends and zero elsewhere, and the orbit weights reduce to the \(n-2\) free signs of the original native-line law.

## 2. Total energy minus pinned energy

Choose one vertex \(i\) from each reflected pair and write \(d_i=D_i\). Give every orbit (even a pinned one) the formal weight above. The exact variance is
\[
 \boxed{\quad
 \operatorname{Var}(C_+-C_-)
 =(n-1)\sum_{i=1}^m d_i^2
       -\sum_{o\ {\rm pinned}}w_o^2 .
 \quad}
\]
Indeed for distinct pairs \(i,j\) the two orbit weights up to sign are \(d_i-d_j,d_i+d_j\), whose squares sum to \(2(d_i^2+d_j^2)\). The single orbit within each pair gives \(d_i^2\); if the fixed vertex exists, its orbit to this pair gives another \(d_i^2\). The displayed identity follows by summing. Thus the variance cannot in general be read from the pinned divergence alone: the same divergence energy can lose different amounts to pinned orbits.

This also yields a uniform normal limit. Let \(\Delta\) be the maximum number of pinned orbits incident to any reflected pair, counting an internal-pair orbit or a fixed-vertex orbit once. Since \((d_i\pm d_j)^2\le2(d_i^2+d_j^2)\), the deletion term is at most \(2\Delta\sum_i d_i^2\). Also every squared coefficient is at most \(2\sum_i d_i^2\). If \(D\ne0\) and \(n-1-2\Delta\to\infty\), the largest coefficient divided by the standard deviation tends to zero, uniformly over all such pinning. For a direct proof, after variance normalization expand \(\log\cos(tx)=-t^2x^2/2+O_t(x^4)\) at each normalized coefficient \(x\); the sum of fourth powers is at most the square of the largest coefficient since the sum of squares is one. Thus the normalized characteristic function tends to \(e^{-t^2/2}\). In particular bounded-degree pinning gives the same limit even for many disconnected pinned paths or non-path structures, so long as the divergence does not vanish.

Exact replay: enumerated all 266,516 labeled configurations for \(2\le n\le6\), with each reflection orbit independently pinned/free and forward/reverse. Direct cyclic-triangle counts agreed with the integer jump formula throughout.

Archive draws: [Fisher geometry of observation fibers](https://github.com/eliottcassidy2000/math/commit/7df3f58fdd61bc726dd33692c8d9ba7e20d60165) suggested conditioning on the fixed reflection data before averaging; [tournament score-fiber ambiguity](https://github.com/eliottcassidy2000/math/commit/9841a5a4ae5037f57b14d517622e930e4f5da3e4) suggested keeping the exact local statistic distinct from full path counts; [signed pentagon stress replay](https://github.com/eliottcassidy2000/math/commit/e4086283dc66bcdf2e03becc379a97c591c5c235) suggested an exact complement check rather than relying only on a limiting Gaussian. The full Moore fractional fixture was a parallel reminder to use the actual constrained variables, not infer a stronger conclusion from an aggregate statistic.
