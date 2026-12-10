# The exact cost of finite-width exterior reservoirs

The optimal deterministic refresh shield needs its two exterior strips to spread out. This note quantifies that necessity. Fix field size Q and α>1, and let H=(α−1)log_Q n, h=floor(H). Besides the inner first-h-rows by last-h-columns corner, allow at most floor(Lh) distinct additional columns to have erasures from those first h rows, and at most floor(Lh) distinct additional rows to have erasures into those final h columns, with fixed L>1. The support sets can be chosen anywhere; locations are not prescribed. Other erasures, such as the interior matching, are not width-limited.

Write \(P(g)=1-\sqrt{1-g}\). If \(G_\gamma,G'_\gamma\) are the row and column integrals on [0,1]² and \(d=(u-G_\gamma)_+\), \(d'=(v-G'_\gamma)_+\), define
\[
C(L)=\inf_{0\le\gamma\le1}
\left\{\int P(\gamma)+L\int_0^1 P(d/L)+L\int_0^1 P(d'/L)\right\}.
\]
Then **the minimum budget for correlation at most n^(−α) with these exterior width limits is \((C(L)+o(1))H^2\)**. The formula uses no cap or marginal restriction on the inner profile: finite width changes the cost of trading inner mass against exterior deficits.

For large L, its exact first correction is
\[
C(L)=C_*+\frac{a^3}{12L}+O(L^{-2}),
\]
where \(a\) is the atom at zero in the [resolvent optimum](https://github.com/eliottcassidy2000/math/blob/8569dbbcf0d992f058ce6677c026f232c04f445a/05-knowledge/results/slack_seminar_ferrers_transport_exact_resolvent_20261210.md), numerically about 0.411321. In particular the leading width penalty is about 0.00580/L. This is a sequential asymptotic: fix L while taking the board limit, then send L to infinity.

## Exact lower problem from exterior Jensen

Use the necessary two-neighborhood bounds from [the global budget theorem](OPTIMAL.md). Partition the first h rows and final h columns into small depth intervals. Average distinct row pairs within each interval and apply Jensen to the inner column blocks as before: at inner erase density p the upper readout on the union is γ=2p−p². In the exterior, all relevant columns belong to one set of size at most Lh (pad with zero columns to equality). Average across this whole set using the same concavity. If the average exterior erasure fraction for this row interval is z, its contribution to the normalized union is at most \(L(2z-z^2)+o(1)\). The distinct-pair correction sums over O_L(h) columns, so for fixed interval mesh it is o(1). Thus to make up deficit d, its exterior cost \(Lz\) is at least \(L P(d/L)\). Apply the same argument to late column intervals with the external row set. The two exterior regions and the inner corner are disjoint, so the three lower charges add. First let n grow with the mesh fixed and then refine it. Errors in deficits cost o(1), since L>1 keeps P uniformly Lipschitz on the possible deficit interval [0,1/L].

## Realizable upper problem

For any inner step profile, independently erase inside its blocks at rates P(γ). Allocate each row's deficit uniformly across one common external column bank of width Lh, at erase probability P(d/L), and use the perpendicular external row bank for column deficits. The outside banks are disjoint from the opposite boundary. For any two different row probabilities p,q on the same column,
\[
p+q-pq=\tfrac12[(2p-p^2)+(2q-q^2)]+\tfrac12(p-q)^2.
\]
Thus even if the two profiles overlap unevenly, their expected union dominates the average of their requirements. The same applies to the column constraint. To implement the argument with integer demands, approximate by a fixed finite step profile using the largest demand within each block. Then use H'=H+O(√(H log H)) in the construction; concentration ensures the original pair inequalities simultaneously. Reserve O(log n) disjoint interior matching entries and use the trimmed-spectrum bound as in [the taper proof](TAPER.md). An O(log log n) slack in H absorbs its polynomial factor. To respect the exact width budget relative to the first floor(H) rows and last floor(H) columns, choose an auxiliary L'<L and use floor(L'H') exterior sites; the o(H) added core vertices also fit the unused width. Let L'↑L after the board limit. Continuity of C(L) for L>1 follows uniformly over profiles from continuity of LP(d/L) on the bounded deficit interval. General measurable profiles may be approximated using block averages in L¹, which also approximate their marginals and cost by bounded continuity. This attains the lower formula.

## Expansion from the dual stability bound

Let \(J_\infty(\gamma)\) be the unrestricted deficit functional, whose exact minimizer γ_* is the unique resolvent profile. Uniformly in γ,
\[
J_L(\gamma)=J_\infty(\gamma)+L^{-1}B(\gamma)+O(L^{-2}),\qquad
B(\gamma)=\tfrac18\left(\int d^2+\int(d')^2\right).
\]
The remainder follows from the Taylor series of P on 0≤d/L≤1/L. Deficits are bounded by one and depend Lipschitz-continuously in L² on γ via the marginal maps, so B is Lipschitz as a scalar function of γ in L². The [strong dual inequality](RIGIDITY.md) yields \(J_\infty(\gamma)\ge C_*+\|\gamma-\gamma_*\|_2^2/8\). Therefore \(J_L(\gamma)\ge C_*+B(\gamma_*)/L+\|\gamma-\gamma_*\|_2^2/8-O(\|\gamma-\gamma_*\|_2/L)-O(L^{-2})\). Completing the square supplies the matching lower expansion; evaluating J_L at γ_* supplies the upper one. The same estimate shows that any O(L^(-2))-minimizer of the finite-width variational problem lies O(L^(-1)) from γ_* in L².

The exact marginal of γ_* is \(G_*(u)=\min(u,1-a)\) and symmetrically on the other axis, so \(B(\gamma_*)=\tfrac14\int_{1-a}^1(u-1+a)^2du=a^3/12\). The finite-width penalty therefore reads only the squared deficit of the optimal marginal, not a new unknown interaction in its inner overlap.


## Exact finite-width resolvent for L≥3

The finite-width minimizer itself has a one-dimensional linear resolvent with a scalar endpoint to select. Set \(g(s)=0\) for \(s\le1/2\) and \(g(s)=1-(2s)^{-2}\) for \(s>1/2\), and write \(k=g'\) almost everywhere. In the constrained version with both inner and external supply, give each marginal a nonnegative price λ(u). The pointwise minimizing inner and exterior rates are respectively \(g(\lambda(u)+\lambda(v))\) and \(g(\lambda(u))\), since \(P'(x)=1/(2\sqrt{1-x})\).

Let \(M_{\rm cap}=1/[2\sqrt{1-1/L}]\), so \(L g(M_{\rm cap})=1\). For M between 1/2 and M_cap, define on [0,M]
\[
(T_M f)(s)=\int_0^M k(s+t)f(t)\,dt+k(s)\int_0^M g(t)f(t)\,dt,
\quad f_M=L(I-T_M)^{-1}k.
\]
Choose the unique M with \(A(M)=\int_0^M(1+g(t))f_M(t)dt=1\). Set \(a_L=\int_0^M g(t)f_M(t)dt\), and let λ be the increasing quantile of \(a_L\delta_0+f_M(t)dt\). Then the exact optimal inner and exterior profiles are \(g(\lambda(u)+\lambda(v))\) and \(g(\lambda(u))\). Substitute them in the original cost \(\int P(\gamma)+2L\int P(e)\).

Indeed \(M_{\rm cap}<5/8\) for L≥3. The first part of T_M has L∞ norm at most \(g(M+1/2)\le65/81\), maximizing \(g(s+M)-g(s)\) at \(s=1/2\); the rank-one part has norm at most \(4\int_{1/2}^{5/8}g(t)dt=1/10\). Thus the positive Neumann series converges uniformly in operator norm. A(M) is continuous by termwise bounded integration and the uniform geometric remainder, and strictly increasing above 1/2 because all terms are nonnegative and the source grows. At 1/2 it is zero; at M_cap the source integral is one and its added g weight is positive. There is a unique root.

The supplied marginal at price s is \(D(s)=L g(s)+a_L g(s)+\int_0^M g(s+t)f_M(t)dt\). It satisfies D(0)=a_L and D'=f_M almost everywhere, precisely the CDF whose quantile selects s. Therefore a positive price means that its actual marginal meets the demand exactly; the zero-price rows with u<a_L are oversupplied, but pay no exterior charge and obey slackness. The pointwise minimizing rules now give global optimality by the dual inequality and strict convexity gives uniqueness. In particular the finite-width optimizer **does** overload its lowest inner rows, and its inner rate is **strictly above 3/4** on a positive region where both prices exceed 1/2. These effects disappear in the dilute limit, and would be suppressed by simply reusing the old marginal and entry caps.


## Weighted column masses remove the L≥3 restriction: every positive equal width

The finite endpoint and its linear solver in fact work for **every L>0**. The convenient sup-norm contraction used above is not the right norm at small L; in L¹ the column mass of the same operator is
\[
g(t+M)-g(t)+g(M)g(t)
=g(t+M)-(1-g(M))g(t)\le g(2M)<1
\]
for every finite M. Hence the resolvent exists for all M>1/2. On compact M intervals it converges uniformly in L¹; A(M) is still continuous and strictly increasing. For any L>0, A(M) tends to infinity as M tends to infinity: on the entire half-line the same column mass is exactly one, because \(g(+\infty)=1\). Each fixed term of the Neumann series for the positive source Lk therefore has limiting integral L, by monotone convergence as M increases. Any finite number of terms contributes that number times L in the limit, proving divergence. Thus there is a unique finite scalar root for every positive equal width, whether or not the earlier finite cap exists. All marginal and pointwise optimality checks are unchanged.

The exact width-constrained budget formula likewise extends to any L>0, taking deficits >L as inadmissible. Here is how to handle saturation without using the Lipschitz bound in the earlier proof. Let \(L'<L\) and replace a width-L feasible profile γ by \((1-\varepsilon)\gamma+\varepsilon\) (mix with the all-ones profile). Both deficits decrease to at most \((1-\varepsilon)L\), so by taking \(L'>(1-\varepsilon)L\) we obtain uniform slack for step approximations and integer placement. As \(L'\uparrow L\), choose \(\varepsilon\downarrow0\); continuity of P on [0,1] and dominated convergence preserve the cost. For the lower bound, relax the width to \(L+\delta\) at fixed δ>0 to absorb block-scale errors even at saturation, pass to the limit, and then send δ down to zero. The variational value is right-continuous: bounded profiles are weakly compact in L², marginals are bounded linear maps, and the convex integrated functional with exterior perspective \(\ell P(d/\ell)\) (extended by +∞ when d>ℓ) is jointly weakly lower-semicontinuous. This gives the required lower limit along any decreasing width sequence. The monotone all-ones slack argument gives left continuity as well.

This norm change and scalar-root criterion give an exact solvable interpolation from very narrow strips to the dilute regime, with no numerical phase-selection step.
