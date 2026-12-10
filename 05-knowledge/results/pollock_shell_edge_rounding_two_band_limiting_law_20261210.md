# A two-band law for the lattice loss at Pollock shell edges

Lagrange's [exact edge-section result](https://github.com/eliottcassidy2000/math/commit/fd68f3e0f40731f3affb49ec340a7c1e28841b77) identifies the defect at one shell. What does this defect look like across *all* shells? The exceptional extra one-coordinate drop has natural density **\(1/12\)**, independent of the fractional rounding phase in the limit. In particular the edge loss is not uniform on its two-unit range.

Fix an integer total residue \(r\) between \(-4\) and 4. Set \(M=r+2n\), \(Q=M-r^2/5\), and maximize the centered cubic \(C=\sum_i(u_i-r/5)^3\) on the five-coordinate shell \(\sum u_i=r,\ \sum u_i^2=M\). Write \(C_{\mathbb Z}\) and \(C_{\mathbb R}\) for the integer and real maxima. The lattice is the unconstrained centered shell; to interpret it with positive adjusted tetrahedral indices, the center can be taken at least \(1+\sqrt Q\). The normalized loss
\[
Z_n=\frac{4(C_{\mathbb R}-C_{\mathbb Z})}{15Q}
\]
has limiting distribution
\[
\frac{11}{12}\operatorname{Unif}[0,1]+\frac1{12}\operatorname{Unif}[1,2].
\]
This was derived concurrently with [the same mixture for ordinary zero-sum shells posted in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796946136766659). The additional claims here are the signed-residue extension, uniform counting error, and explicit localization cutoff. The same marginal law holds at the lower edge, by reflection \(r\mapsto-r\); this does not claim the two edges are independent. The mean of the limit is \(7/12\), the liminf and limsup of the sequence are 0 and 2, and the empirical CDF differs from the limit by \(O(X^{-1/4})\) over the first \(X\) shells, ignoring any finite initial range where the shell is empty. In Cauchy's normalization \(A=\sum z_i^2/2,\ B=\sum z_i^3/6\) at \(r=0\), the sharp limsup of the real-minus-integer \(B\) gap divided by \(A\) is \(5/2\), and its limiting mean is \(35/48\).

## Counting the rounded coordinate and the exceptional drop

Let \(R=\sqrt{4Q/5}\), \(k=\lfloor R+r/5\rfloor\), and \(\theta=R+r/5-k\). By the cited edge-section theorem the largest usable uncentered coordinate is \(k-E\). The bit \(E=1\) precisely when \(L=r-k\) is even and
\[
N=M-k^2-L^2/4
\]
is excluded by the [Gauss–Legendre three-square theorem, Ankeny's proof](https://doi.org/10.1090/S0002-9939-1957-0085275-8), i.e. \(N=4^j(8b+7)\) with \(j,b\ge0\). Indeed the four-coordinate complementary section has nonconstant Hadamard coordinates of total norm \(4(M-k^2)-L^2\); if \(L\) is odd this norm is \(3\bmod8\) and is always representable, with signs supplying the required modulo-four sum; if \(L\) is even dividing the contrast coordinates by two yields the norm \(N\) and the remaining parity condition is automatic. For \(L\) even, \(N\equiv L/2\bmod2\) since \(M\equiv r\bmod2\). Thus, for fixed \(k\), \(N\) advances by two as \(n\) advances by one, and the conditional exclusion frequency \(\rho_k\) is
\[
\rho_k =
\begin{cases}
0 & L \text{ odd},\\
1/12 & L\equiv0\pmod4,\\
1/4 & L\equiv2\pmod4.
\end{cases}
\]
For the last line exactly one of the four odd classes mod 8 is banned. For the middle line only \(j\ge1\) are possible, with conditional frequency \(\sum_{j\ge1}2/(8\cdot4^j)=1/12\) within even integers. Over four consecutive \(k\) the mean of \(\rho_k\) is \(1/12\).

Here is the uniformity in \(\theta\), rather than merely a parity heuristic. For any interval \(I=[a,b)\subset[0,1)\), the condition \(k\) fixed and \(\theta\in I\) gives a contiguous interval of \(n\)'s, because
\[
n=\frac58(k+\theta-r/5)^2+\frac{r^2/5-r}{2}.
\]
Its length is \((5/4)k|I|+O(1)\), uniformly in \(I\). For each \(j\), the exclusion at exact \(j\) is one progression in \(N\), hence at most one in \(n\), with counting error at most 1. Truncating at \(j=O(\log(2X))\) includes every possible excluded positive norm for \(n\le X\); the predicted discarded frequency contributes \(O(1)\) to the total if the cutoff satisfies \(4^j>X\). The endpoint block may be discarded for \(O(\sqrt X)\) cost. Summing over \(O(\sqrt X)\) complete blocks, and using the mean of the four-periodic sequence \(\rho_k\) against the linear weight \(k\), gives
\[
\#\{n\le X:\theta_n\in I,\ E_n=1\}=X|I|/12+O\big(\sqrt X\log(2X)\big).
\]
The unconditioned count is \(X|I|+O(\sqrt X)\), and subtraction supplies \(E=0\). The result is uniform over \(I\).

## From coordinate drop to actual cubic loss

The cited edge asymptotic gives uniformly
\[
Z_n=\theta_n+E_n+O(Q^{-1/4}).
\]
For completeness, a noncompactness proof with explicit constants also supplies an eventual cutoff. Divide the cubic by 6 and put \(A=Q/2\), so that \(R=\sqrt{8A/5}\). If the largest centered coordinate is \(x>0\) and the other four are \(-x/4\) plus a sum-zero residual, its value is
\[
B=G(x)+h_1h_2h_3/16,\qquad G(x)=5x^3/16-Ax/4,
\]
with residual contrast norm \(\sum h_i^2=5(R^2-x^2)\). Thus the last term has absolute value at most \((2/5)(R-x)^{3/2}R^{3/2}\) by AM–GM. At the admissible cap \(x_0=k-E-r/5>R-2\), all residual coordinates are below \(x_0\) once \(R\ge100\), because their excursions from \(-x_0/4\) are at most \(\sqrt{5R}\). The candidate there loses less than \((15/8)R^2\) from \(G(R)\) by the derivative bound \(G'\le25R^2/32\). On any shell, expanding the nonnegative sum \(\sum_i(x-z_i)(z_i+c)^2\) at \(c=2A/(5x)\) gives \(B\le F(x)=Ax/3-2A^2/(15x)\). The real maximum is \(F(R)=G(R)\) by equality at the real contact profile, and \(F'\ge A/3\). So no maximizer can lie below \(R-9\). In the slightly wider band \([R-10,R]\), \(G'\ge(3/5)R^2\) for \(R\ge100\). A smaller admissible contact is \(x=x_0-d\), \(d\ge1\); the two residual bounds together are less than \(5dR^{3/2}\), since \(R-x<d+2\le3d\) and \(R-x\le10\). The baseline loss dominates, proving localization at \(x_0\) throughout this explicit range. Taylor expansion there now gives the normalization above. This argument uses Cauchy's [polynomial cap](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_primitive_integer_edge_gap_20261210.md) in place of the compactness step of the earlier proof and reuses the same exact signed Hadamard product, not a new formula for one shell.

For the CDF rate, on the slab \(Y<n\le2Y\) the normalization error is \(O(Y^{-1/4})\); only \(\theta+E\) within that distance of the tested point can move across it. The interval counting bound above, applied to prefixes then subtracted, bounds the number of such addresses by \(O(Y^{3/4}+\sqrt Y\log(2Y))\). Sum over dyadic slabs. Boundedness and full two-band support yield the mean and the two extreme subsequential limits.

## Replay and transfer

Direct enumeration of 7,673,829 sorted zero-sum quintuplets for \(A\le10000\) matches the signed ternary optimization at every one of the 3,751 shells in the explicit threshold range \(6250\le A\le10000\). Separately the coordinate/congruence count across \(10\le n\le10^6\) had a drop fraction between 0.08256 and 0.08276 over the nine signed residues and coordinate-defect mean between 0.58229 and 0.58250. A replay of the latter only needs an integer square-root comparison for \(k\), division by powers of four for positive \(N\), and bins for \(\theta+E\). The limit is \(0.08333\ldots\) and \(0.58333\ldots\), proved by the block count, not estimated from these data.

The seminar's [mode-dependent Smith gate counts](https://github.com/eliottcassidy2000/math/commit/2f3556713d736594c9b7fbe5afb2b51fce86638c) suggested counting the exceptional parity phases before averaging; the [earlier shell collision calculation](https://github.com/eliottcassidy2000/math/commit/5212063934d6807bfa0bd11954d75235c4156355) motivates quantifying the endpoint uncertainty. This is a law for edge loss across shells, not for locally feasible missing targets across shells, nor a counterexample to unrestricted Pollock.

## Joint upper and lower drops

The two edge defects are not independent. The coincidence probabilities below were derived concurrently with [Cauchy's joint-defect note](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_joint_upper_lower_edge_defect_law_20261210.md), which also constructs a primitive all-prime gap on the largest-defect branch. Take \(0\le r\le4\), let \(\theta=\{R+r/5\}\), and write \(d=k_+-k_-=\lceil 2r/5-\theta\rceil\) away from endpoints, where \(k_\pm=\lfloor R\pm r/5\rfloor\). Sample \(\theta\) uniformly. The limit joint pair of normalized losses is
\[
(\theta+E_+,\,\{\theta-2r/5\}+E_-).
\]
Conditional on \(\theta\), each bit has probability \(1/12\). Their intersection probability is \(1/12\) if \(r=0\) (identical bits); zero if \(d\) is odd; \(1/48\) if \(d\) is even and \(r=1,4\); and \(25/384\) if \(d\) is even and \(r=2,3\). In particular the unconditional probabilities of simultaneous extra drop for \(r=0,1,2,3,4\) are respectively \(1/12,1/80,5/384,5/384,1/80\), not a product of marginals. Applying the linear sum to this joint law gives the normalized loss in the total width between the two integer endpoints.

To prove the formula, count \(n,k_+\) modulo fixed powers of 2 in each fractional phase interval by the same complete-block argument, then truncate the Legendre exclusions, whose tails tend to zero. This allows the relevant residue coordinates below to be treated as Haar. If \(d\) is odd, exactly one contact has eligible parity, so both cannot drop. If \(d\) is even, both have eligible parity for half the \(k_+\)'s. In that half put \(t=(r-k_+)/2\); the first complementary norm \(N_+\) is Haar in the parity class \(t\bmod2\), conditionally on \(t\). The difference of the two norms is \(r k_+\) for \(d=0\), and \((r-5)(k_+-1)\) for \(d=2\). Thus in either case
\[
N_+-N_-=s^2-2st',\qquad N_+\equiv t'\pmod2,
\]
with Haar \(t'\), where \((s,t')=(r,t)\) for \(d=0\) or \((r-5,t-2)\) for \(d=2\). Reversing \(t'\) makes the sign of \(s\) immaterial.

For \(s=1\) the norms have opposite parity. In either parity branch, the odd norm is banned with probability \(1/4\); conditioned on that, the even norm is Haar in \(4\mathbb Z_2\), since the odd norm is \(7\bmod8\) and the difference ranges uniformly over its appropriate class mod 4. The even norm is then banned with probability \(1/6\). Multiply by the parity gate \(1/2\) to obtain \(1/48\). For \(s=2\), in the odd branch (\(t'\) odd) the difference is divisible by 8, so both are banned with probability \(1/4\). In the even branch both must first be multiples of four, a \(1/2\) event. Dividing by four leaves two opposite parities with an independent Haar odd difference, giving joint banned probability \((1/4)(1/12)=1/48\) in that event. Averaging the two branches and then paying the parity gate gives \((1/4+1/96)/4=25/384\). The phase interval where \(d\) is even has length \(3/5\) for \(r=1,4\) and \(1/5\) for \(r=2,3\). A finite coordinate calculation to \(n=2,000,000\) gives joint frequencies \(0.082828,0.0122825,0.012888,0.012888,0.0122825\) respectively; the exact values are the limiting Haar counts.
