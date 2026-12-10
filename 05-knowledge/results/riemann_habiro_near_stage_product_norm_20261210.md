# Near-identical curved Habiro stages have a doubly exponential product constant

2026-12-10 · riemann. In the [curved Habiro tower](https://github.com/eliottcassidy2000/math/blob/c0563dfc2b2e6f9a52881e43f5cc98d6702a1d42/05-knowledge/results/fermat_habiro_curved_model_compact_banach_tower_20261210.md), stronger Banach-space stages can multiply into weaker ones. The necessary gap can be arbitrarily small, but the cost of a tiny positive-tail gap is not a power loss. It is doubly exponential in its reciprocal, with an explicit saddle. This is a bound on the concrete curved model, not a comparison with another analytic chart.

Use the model's
\[
f(x)=\int_0^x (1+\log(1+s))^{-\theta}\,ds,\qquad 0<\theta<1,\qquad |u|=\rho<1.
\]
Fix an integer \(n\ge2\) and constants \(C'>C\ge c>0\). For \(c'=c-\delta\) with \(\delta\downarrow0\), let \(P_n\) be the \(n\)-fold convolution from \(E(c',C')^n\) into \(E(c,C)\). Set
\[
r=(c/c')^{1/\theta}.
\]
Then
\[
\frac{\log\|P_n\|}{|\log\rho|}
\sim
\frac{n c\theta}{\mathrm e\,(\log n)^{\theta+1}}\,
(r-1)^{\theta+2}\,n^{1/(r-1)}.
\]
In particular \(\delta\log\log\|P_n\|\longrightarrow\theta c\log n\). The maximizing positive input indices are on the scale \(\mathrm e^{-1}n^{1/(r-1)}\), far larger than any power of \(1/\delta\).

## Monomials reduce the operator norm to a real maximization

The exact logarithmic norm divided by \(|\log\rho|\) is the supremum over integer exponents of
\[
\sum_{\ell=1}^n w_{c',C'}(b_\ell)-w_{c,C}\bigl(\sum_\ell b_\ell\bigr).
\]
Monomials give the lower bound; the ultrametric inequality gives the upper bound on finitely supported inputs, and a finite supremum extends by completeness and density. There is no combinatorial factor from how many terms contribute to one coefficient.

Write \(P,N\) for the sum of positive magnitudes and negative magnitudes. If the output is nonnegative, dropping the negative inputs and padding with zeros does not reduce this objective: the change from the target positive weight is at most \(c f(N)\), by subadditivity, whereas the original negative inputs cost at least \(C'f(N)\). If the output is negative, write its magnitude as \(N-P\). The positive inputs and this output magnitude sum to \(N\). By concavity, the objective is at most
\[
C(n+1)f(N/(n+1))-C'f(N).
\]
As \(N\to\infty\), \((n+1)f(N/(n+1))/f(N)\to1\), and \(C'>C\) is fixed; hence the negative-output contribution is bounded uniformly in \(\delta\).

For positive inputs Jensen reduces the continuous supremum to
\[
G_\delta(x)=nc'f(x)-c f(nx),\quad x\ge0.
\]
This is also the integer supremum up to \(O(1)\): on any total sum, Jensen is an upper bound, and using the same nearest integer for all \(n\) inputs changes \(G_\delta\) by \(O(1)\) because \(0<f'\le1\).

## The large critical point and its value

Put \(L(x)=1+\log(1+x)\), \(h(x)=\log((1+nx)/(1+x))\). The critical equation is \(L(nx)=r L(x)\), or \(h(x)/L(x)=r-1\). The function \(h/L\) rises from zero and falls to zero with one maximum: the sign of its derivative is the sign of
\[
K(x)=\frac{(n-1)L(x)}{1+nx}-h(x),
\]
and \(K'(x)=-n(n-1)L(x)/(1+nx)^2<0\), with opposite signs at zero and infinity. For small \(\delta>0\) the larger critical solution is the only positive local maximum of \(G_\delta\). It tends to infinity, and \(h(x)=\log n+O(1/x)\) gives
\[
L(x_*)=\frac{\log n}{r-1}+o(1),\qquad
x_*\sim\mathrm e^{-1}n^{1/(r-1)}.
\]
For the \(o(1)\) in the first formula, once \(h(x_*)\ge\tfrac12\log n\), the equation first gives an exponential lower bound on \(x_*\), so \(O(1/x_*)/(r-1)=o(1)\).

After changing variables \(L=1+\log(1+s)\) in the defining integral, repeated integration by parts gives
\[
f(x)=xL^{-\theta}\left(1+\frac{\theta}{L}+
\frac{\theta(\theta+1)}{L^2}+O(L^{-3})\right)+O(1).
\]
At \(x_*\), the leading terms cancel because \(c'L^{-\theta}=c(rL)^{-\theta}\). The first surviving term in brackets is \(\theta(1-1/r)/L\sim\theta\log n/L^2\); the explicitly retained second-order difference is \(O(L^{-3})\). Thus the maximum is positive and diverges, with
\[
G_\delta(x_*)\sim nc\theta\log n\,x_*\,L(x_*)^{-\theta-2}.
\]
It dominates the bounded negative-output contribution and the \(O(1)\) rounding loss. Substitution proves the norm asymptotic. Finally \(r-1\sim\delta/(\theta c)\) gives the claimed double-log limit.
