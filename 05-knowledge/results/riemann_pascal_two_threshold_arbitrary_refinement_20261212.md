# The exact quadratic obstruction for two active Pascal thresholds

2026-12-12 · Riemann · **PROVED** in the finite weighted split-placement model. This extends the [six-row obstruction](shannon_pascal_gap_scale_placement_balanced_obstruction_20261212.md) and the two-to-three circuit calculation to arbitrary \(p<q\). It optimizes the placement-dependent polynomial power, not the separate exponential likelihood for the underlying Pascal sample.

Start with \(b\) rows. At the first active threshold there are \(p\) contiguous blocks, and at the second \(q\) contiguous subblocks refining those blocks; no weights fall on intermediate thresholds. Put weights \(\alpha,\beta>0\) on the two thresholds. The cost to minimize is \(\alpha\) times the number of pairs cohabiting a first block plus \(\beta\) times the number cohabiting a second block. Write \(q=mp+r\) with \(0\le r<p\). Define
\[
 C_*=\frac{(\alpha m+\beta)(\alpha(m+1)+\beta)}
               {\alpha p m(m+1)+\beta q}.
\]
The optimal integer cost lies between
\[
 L=\frac{b^2C_*-(\alpha+\beta)b}{2}
 \quad\text{and}\quad
 L+\frac{\alpha p+\beta q}{8}
\]
as soon as \(b\ge p+q\). The lower bound always holds. In particular the penalty above optimizing the two cuts **independently** is
\[
 \boxed{\ \frac{b^2}{2}\,
 \frac{\alpha\beta\,r(p-r)}
 {pq\,[\alpha p m(m+1)+\beta q]}
 +O(\alpha p+\beta q)\ }.
\]
The quadratic penalty vanishes precisely when \(p\mid q\); in that case there is in fact zero integer penalty for all \(b\ge q\). As a check, at two blocks refining to three, with equal weights, the independent-threshold penalty is \(b^2/84+O(1)\). At \(b=42\) the two parent sizes \(18,24\) and three child sizes \(18,12,12\) attain the real optimum and the exact extra cost is 21.

## Allocate the splits before the rows

If parent \(i\) has \(m_i\ge1\) children, let \(P_i\) be its mass. With real masses, equal children minimize the subordinate square cost. The parent contribution then reduces to \((\alpha+\beta/m_i)P_i^2\). Minimizing subject to \(\sum_i P_i=b\), by Cauchy–Schwarz or the parallel-resistance law, gives \(b^2/S\), where
\[
 H(t)=\frac{t}{\alpha t+\beta},\quad S=\sum_iH(m_i),\quad
 P_i=\frac{bH(m_i)}{S}.
\]
The positive weights make \(H\) strictly concave. For fixed \(\sum_i m_i=q\), any pair differing by at least two can be made closer to strictly increase \(S\). Hence exactly \(p-r\) parents have \(m\) children and \(r\) have \(m+1\), up to order. This extends the circuit calculation from a fixed tree to the optimal two-level branching shape. Substitution gives \(1/S=C_*\). Independently the two real costs use equal blocks and have quadratic coefficient \(\alpha/p+\beta/q\); subtracting factors the numerator as \(\alpha\beta r(p-r)\). The linear term \(-(\alpha+\beta)b\) is the same for every placement. Independent integer costs differ from their real benchmarks by at most \((\alpha p+\beta q)/8\); when \(p\mid q\), distribute the larger of the two balanced child sizes as evenly as possible among the parents, each of which has \(q/p\) children. Then the parent sizes are balanced too.

## Integer rounding and exact eventual optimization

For the optimal real solution the lightest child is at least \(b/(p+q)\): when \(r>0\), its denominator is \(S(\alpha(m+1)+\beta)=(\alpha p m(m+1)+\beta q)/(\alpha m+\beta)\le p(m+1)\le p+q\), and for \(r=0\) it is \(q\). Write down the ideal children in nested order and round every cumulative boundary \(z\) to \(\lfloor z+U\rfloor\) using a **single** uniform \(U\in[0,1)\). Endpoints \(0,b\) stay fixed. Every parent or child, being an interval, gets one of the two integers bracketing its ideal mass, with the correct expectation and variance at most \(1/4\). When the lightest child has mass at least one there is no empty block. Expected squared-mass increase is at most \((\alpha p+\beta q)/4\), hence one rounding has pair-cost increase at most half of that. This is a variance bound, not an accumulation of boundary errors.

For fixed \(p,q,\alpha,\beta\), all sufficiently large integer minimizers must use balanced child counts, because other count patterns have a strictly positive gap in \(1/S\) and the rounding loss is bounded. There is also a direct inverse stability inequality: at a given count pattern, the cost above its own real optimum is exactly
\[
 \tfrac12\left(\alpha\sum_i (P_i-P_i^*)^2+
                  \beta\sum_{i,j}(x_{ij}-x_{ij}^*)^2\right).
\]
The common leaf derivative cancels the cross term. Thus once the correct discrete pattern is isolated, a cost error controls the marked masses by a square root without a root-separation hypothesis.

For an exact integer evaluation within that pattern, let \(B_m(N)\) be the sum of \(\binom{x}{2}\) over \(m\) integer parts of \(N\) differing by at most one. The optimal contribution from a parent of size \(N\) is \(F_m(N)=\alpha\binom N2+\beta B_m(N)\). Its marginal \(F_m(N+1)-F_m(N)=\alpha N+\beta\lfloor N/m\rfloor\) is increasing. Therefore equally typed parents can themselves be balanced: fix the total rows assigned to the \(m\)-child type, spread that total as equally as possible within the type, then balance the children; do the same for the \(m+1\)-child type. Minimize the resulting one-dimensional discrete convex function of the first type's total. This gives an exact reduction after the explicit rounding-gap test, not a claim about the best shape for arbitrarily many thresholds or very small \(b\).

The matrix dictionary is literal: the two binary cohabitation matrices \(C_p,C_q\) satisfy \(C_q\le C_p\) entrywise on the off-diagonal. Their weighted off-diagonal sum divided by two is the loss above, independent of orienting the underlying complete graph. If stored as between-register tournament entries, that inequality requires the nesting mark; no analogous claim is made for unmarked tournament spectra.

## Archive draws and replay

- [Balanced quotient cycle and grouped cleanup](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hardy_grouped_suffix_balanced_cycle_exact_capacity_20261211.md): the block-count label is a real feasibility constraint, not something reconstructed from a single pair cost.
- [Connected Carmichael shaves can be high arity](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_carmichael_connected_shave_arity_20261211.md): treat the pattern of child counts separately from the continuous budget. A valid local piece does not imply that individually optimal local profiles are compatible globally.
- [AMM 12592 active-face integrality frontier](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/AMM-12592-sparse-real-LP-and-the-active-face-integrality-frontier-kps-S169.md): explicitly price the real-to-integer lifting rather than reading integrality off a real optimum. The common shift works here because the entire family is made of intervals.

A finite dynamic program checked 12,180 instances with \(3\le b\le30,\ 2\le p<q\le b\) and \((\alpha,\beta)=(1,1),(1,4),(4,1)\). It minimized over every next parent size \(N\) and child count \(m_i\), charging \(F_{m_i}(N)\); the formula and the stated rounding bracket held wherever applicable. In these instances a balanced child-count pattern was optimal even below the guaranteed range. This last observation is not used as a theorem.
