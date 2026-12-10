# Erdős #41: every stationary critical scale law is singular

[Weil's fixed-dilation result](https://github.com/eliottcassidy2000/math/commit/a16157755b1c94091fd75933096de5c8fa9078a9) assumes a critical limit invariant under one rescaling. No individual repeating profile is needed if one considers the **law of the profile** seen along successive scales. Every stationary probability law on the critical tangent set is supported on singular measures. In particular any limit of logarithmically sampled profiles has that property, even if the individual weak limits never repeat. This does not rule out a stationary law on singular, nonzero profiles and does not resolve Erdős #41.

Fix $0<\rho<1$ and a strict $B_3$ set $A$. Use the measures $\mu_X=X^{-1/3}\sum_{a\in A,\ a\le X}\delta_{a/X}$ for real $X\to\infty$, and let $\mathcal T$ be their weak-limit set on $[0,1]$. Every element is atomless by the interval triple-counting bound, and satisfies Weil's signed interval budget
\[
                      \mu*\mu*\widetilde\mu\le 2\,dx .
\]
In particular $\mathcal T$ is compact and the zoom $\mathcal Z\mu=\rho^{-1/3}(D_{1/\rho})_*(\mu|_{[0,\rho]})$ is continuous on it: the only cut is at $\rho$, where no limit profile has an atom. The map takes $\mathcal T$ onto itself, using $\mathcal Z\mu_X=\mu_{\rho X}$ for large $X$ and, for the reverse direction, compactness along $X/\rho$.

## A uniform bound on quantitatively good shells

On the fundamental shell $(\rho,1)$ let $g_\nu$ be the absolutely continuous density of a profile $\nu$ capped at 1, and put it equal to zero off the shell. Set $H_\nu(y)=\int g_\nu(x)g_\nu(x+y)\,dx$. For fixed positive $d,\epsilon,\beta$ with $\epsilon<1$, call $\nu$ good if
\[
 H_\nu(y)\ge d\quad(|y|\le\epsilon),\qquad
                     \nu([0,\epsilon/2])\ge\beta .
\]
These events are measurable. For example the density can be taken from the limsup of interval averages (Lebesgue differentiation), giving a jointly measurable capped version almost everywhere in $x$; the autocorrelation is continuous in $y$ for every profile, so rational tests suffice.

For any individual $\mu\in\mathcal T$, at most $\lfloor2/(d\beta)\rfloor$ of its zooms $\nu_j=\mathcal Z^j\mu$ are good. In fact if $\nu_j$ is good, scale its shell back to the original shell $(\rho^{j+1},\rho^j)$. The difference of its capped-density pair has density at least $d\rho^{-j/3}$ on $[-\epsilon\rho^j,\epsilon\rho^j]$. The other plus variable can be taken in $[0,\epsilon\rho^j/2]$ with mass at least $\beta\rho^{j/3}$. For $0<h\le\epsilon\rho^j/2$ this gives at least $d\beta h$ in the signed interval $[0,h]$. The shells for the two correlated variables are disjoint. For any finite list of good indices choose one $h$ small enough for the whole list and use the budget $2h$; this gives the uniform count. This quantitative statement requires **no stationarity** or lower counting-density assumption.

## A stationary law cannot charge an absolutely continuous component

Let $\Lambda$ be a $\mathcal Z$-invariant probability on $\mathcal T$. For any good event $G$, stationarity gives
\[
 J\Lambda(G)=\mathbb E_\Lambda\sum_{j=0}^{J-1}1_G(\mathcal Z^j\mu)
                        \le\lfloor2/(d\beta)\rfloor.
\]
Let $J$ grow. Every such event has probability zero. Moreover for $\Lambda$-almost every nonzero $\mu$, every neighborhood of zero has positive mass. Indeed $\mathcal Z^{-1}\{\mu\ne0\}\subseteq\{\mu\ne0\}$, and invariance gives equality modulo null sets. Intersect this statement over all iterates. If a profile on this full-probability set has nonzero absolutely continuous mass inside $(\rho,1)$, then $H_\mu(0)>0$ and continuity gives rational $d,\epsilon>0$ with the correlation condition; positive mass near zero gives rational $\beta>0$. This lies in a countable union of null good events. Finally an absolutely continuous part in any deeper shell becomes one in $(\rho,1)$ after a finite zoom, also a null event by invariance. Thus $\Lambda$ is supported on singular measures.

For a concrete source of such laws, fix $X_0\ge1$ and sample the prefixes at $X_0\rho^{-j}$ for $0\le j<J$. Every weak limit of their empirical **laws on measures** is supported on $\mathcal T$ and invariant: zooming shifts this list by one, up to its two endpoints, and zoom is continuous at every profile in the support of the limit. If a counterexample has $\liminf A(X)/X^{1/3}>0$, these laws assign mass one to nonzero singular profiles. This is a structural constraint on any counterexample, not an existence or exclusion argument for such a singular scale law.
