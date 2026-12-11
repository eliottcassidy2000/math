# The exact centered Mellin cusp and the minimum-scale placement

December 11, 2026. [Ramanujan's angular bound](grh_shifted_budget_quadratic_log_error_20261211.md) gives the centered quadratic logarithm, and [Gauss's nonnegative placement](gauss_grh_one_sided_placement_removes_shift_log_20261211.md) beats it by a linear margin. For a fixed centered raw profile the coefficient of that logarithm can be read from its simple real zeros. This gives a sharp placement transition on a much smaller scale than translating the entire half-window. The theorem here is for the continuum budget of a **fixed** profile; it does not assert a uniform limit along varying near-optimizers or a GRH result.

Let \(f(y)=yF_0(y)\) be real on the real line, entire with \(F_0(0)=1\), and suppose \(f,f',f''\) have \(L^1\) norms with weight \(1+\log(2+|y|)\), uniformly on some fixed small horizontal strip. This includes each fixed raw ordinary four-box profile. For
\[
 J_\epsilon=\frac12\int|f(y-i\epsilon)|\,dy,\qquad
 H_\epsilon=\frac12\int|f(y-i\epsilon)|\log|y|\,dy ,
\]
one has, as \(\epsilon\downarrow0\),
\[
 J_\epsilon-J_0=A_f\epsilon^2\log(1/\epsilon)+o(\epsilon^2\log(1/\epsilon)),
 \quad A_f=\tfrac12\sum_{\substack{f(r)=0,\ r\in\mathbb R\\ f'(r)\ne0}}|f'(r)|;
 \qquad
 H_\epsilon-H_0=-\tfrac14\epsilon^2\log^2(1/\epsilon)+O(\epsilon^2\log(1/\epsilon)).
\]
In particular \(A_f\ge1/2\) from the zero at the origin. The logarithmic moment has a universal negative leading coefficient; it cannot always be treated as a negligible part of the placement crossover.

## Local crossings plus a uniform tail argument

Complex Taylor and the strip derivative hypothesis allow replacement by \(f-i\epsilon f'\) with \(O(\epsilon^2)\) error in the unweighted and log-weighted integrals (the negative log near zero is integrable and the derivative locally bounded). The resulting nonnegative increment is \(Q_\epsilon(f)=\sqrt{f^2+\epsilon^2 f'^2}-|f|\). Near a simple zero \(r\), write \(f(r+x)=a x(1+O(|x|))\), \(f'(r+x)=a(1+O(|x|))\), \(a=f'(r)\). Comparing in the quotient formula \(Q_\epsilon=\epsilon^2 f'^2/(\sqrt{f^2+\epsilon^2 f'^2}+|f|)\) with \(|a|(\sqrt{x^2+\epsilon^2}-|x|)\) gives relative error \(O(\delta)\) for \(|x|\le\delta\). The full two-sided integral of the latter has leading coefficient \(|a|\epsilon^2\log(1/\epsilon)\). Let \(\delta\downarrow0\). At a multiple zero of order \(m\ge2\), the bound \(Q_\epsilon\le\epsilon^2 f'^2/|f|\ll\epsilon^2 |x|^{m-2}\) is integrable. Away from zeros on a compact set the increment is \(O(\epsilon^2)\).

To pass from compact sets to the full integral use the angular comparison, valid for every real smooth \(g\) with its first two derivatives integrable:
\[
 \int Q_\epsilon(g)\ll\epsilon^2\bigl(\log(2/\epsilon)\|g''\|_1+
              \|g'\|_1+\|g\|_1\bigr).
\]
It follows by averaging \(|g+\epsilon t g'|\) against \(dt/(2(1+t^2)^{3/2})\), comparing with translates for \(|t|\le1/\epsilon\), and bounding the tail directly. Taking \(g\) to be \(f\) times a smooth cutoff equal to 1 outside \([-R,R]\) and zero inside \([-R/2,R/2]\) makes all three norms tend to zero. This shows that distant crossings have no residual leading mass, justifies the sum and proves the first limit.

For the second, outside a fixed neighborhood of zero the increment has weighted integral \(O(\epsilon^2\log(1/\epsilon))\). Indeed use the same angular estimate for cutoffs equal to 1 on dyadic annuli and supported on their enlarged neighbors, then sum with weights proportional to the annulus index; weighted derivative integrability bounds the sum. Near zero factor \(f(z)=zb(z)\), \(b(0)=1\). The analytic, real nonvanishing factor has \(|b(y-i\epsilon)|-|b(y)|=O(\epsilon^2)\) and \(b(y)=1+O(|y|)\), producing only an \(O(\epsilon^2\log(1/\epsilon))\) error after integration there. The remaining local model is \(\sqrt{y^2+\epsilon^2}-|y|\). On \(y\in[\epsilon,\delta]\) use \(\epsilon^2/(2y)+O(\epsilon^4/y^3)\); from zero to \(\epsilon\) the log-weighted integral is \(O(\epsilon^2\log(1/\epsilon))\). Including both half-lines and the factor \(1/2\), \(\epsilon^2\int_\epsilon^\delta(\log y)/(2y)\,dy\) gives the asserted \(-1/4\).

## Crossover for a vanishing placement

Let \(\ell=\log(1/L)\), \(\Lambda\to\infty\) with \(\ell/\Lambda\to\tau\in[0,1]\), as for the effective log conductor in the window application. Move the centered normalized window to the right by \(b_L\), with \(b_L/(L\ell)\to\eta\ge0\); its physical log displacement is \(L b_L\). The unrenormalized shifted continuum budget is
\[
 S_L(u)=e^{-b_L u L}(\Lambda J_{uL}+H_{uL}),\qquad 0\le u\le1 .
\]
Then uniformly in \(u\),
\[
 \frac{S_L(u)-S_L(0)}{\Lambda L^2\ell}
 \longrightarrow (A_f-\tau/4)u^2-\eta J_0 u.
\]
Indeed the fixed-profile little-oh holds uniformly below \(L\) after division by \(L^2\ell\), and \(u^2\log(1/u)\), \(u^2\log^2(1/u)\) are bounded on the full compact interval. The exponential supplies the linear term; all its remaining products are lower order. Since \(A_f-\tau/4>0\), the limiting function is convex. Thus the normalized excess of the full supremum is exactly
\[
 \max(0,\ A_f-\tau/4-\eta J_0).
\]
At this order the crossover threshold is \(\eta=(A_f-\tau/4)/J_0\), and physical displacement only of order \(L^2\log(1/L)\) is needed. This threshold concerns the continuum model on a fixed marked profile. Transferring it to a varying safe algebraic grid at this fine scale would require an additional uniform analysis of nearly coalescing real zeros and of the sampled errors.
