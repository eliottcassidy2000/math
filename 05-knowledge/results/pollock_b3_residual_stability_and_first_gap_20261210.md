# Stability and first gap for the economical shared Pollock obstruction

December 10, 2026. Strengthen [Euler's exact equality classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796913727939269) of the [Sidon bank obstruction](https://github.com/eliottcassidy2000/math/commit/f190e6b10f72397845e97e6a38c395337911bc89). Let \(B\) be a bank of \(k\) short values which is \(B_3\): two three-term multisets (repetitions allowed) have equal sum only when identical. Let \(X\) be \(m\) distinct fully missed targets in a single common long-support cell. Put \(U=X-B\), and write
\[
 D=|U|-\left(km-\binom m2\right).
\]
All statements below are about the shape of the residual union. They do not assert the arithmetic exception set contains any specified pattern.

**Stability.** For \(5\le m\le k\), if \(D\le m^2/64\), some negative translate \(z-B\) contains all but at most \(3D/m\) targets. More precisely, if it contains \(L\) targets as constructed below, then
\[
 D\ge (m-L)(L-1).
\]
**Sharp first gap.** For \(64\le m\le k\), the first possible positive defect is exactly \(m-2\). It is attained in the additive model by displacing one target from a negative translate.

## How the defect pays for missing edges and reused intersections

Make the overlap graph on \(X\), joining distinct targets iff their residual lists intersect. Each intersecting pair shares exactly one residual since \(B_3\) implies \(B_2\), hence nonzero bank differences are unique. If \(r_y\) is the number of target lists through residual \(y\), then exactly
\[
 D=\#\{\text{nonedges in the overlap graph}\}
     +\sum_{y\in U}\binom{r_y-1}{2}.
\]
Indeed the pair count is \(\sum_y\binom{r_y}2\), whereas the loss from the raw total \(km\) is \(\sum_y(r_y-1)\). Triple or higher reuse is not replaceable by a missing-edge count.

Choose a target \(x_0\) with at most \(2D/m\) nonneighbors. Its \(r\ge m-1-2D/m\) neighbors have distinct roots \(e_i-e_j\) encoding \(x-x_0=b_i-b_j\). Two such neighbors overlap **exactly** when their roots share a first or second index: if the root difference evaluates to another bank difference, the equality of three-term sums makes it a literal single-root difference, and conversely. Thus the graph induced on this neighborhood is the rook graph on its ordered pairs of indices.

Pick in that rook graph a vertex with at most \(2D/r\) nonneighbors. Its neighbors split into \(A\) in its row and \(C\) in its column. Every cross pair \(A\times C\) is missing, so \(|A||C|\le D\). For \(D\le m^2/64,\ m\ge5\) one has \(r\ge3m/4,\ r\ge4\), and \(|A|+|C|\ge r-1-2D/r\ge r/2\). The larger family has size at least \(r/4\), so the smaller has size at most \(4D/r\). The larger family, its central rook vertex and the original target \(x_0\) together give at least
\[
 r+1-6D/r\ \ge\ m-10D/m
\]
targets on a translate of \(B\) or \(-B\). A positive translate of this size would put every one of those targets through one common residual. Since its size is at least \(27m/32\), its contribution \(\binom{\lceil27m/32\rceil-1}{2}\) already exceeds \(m^2/64\) for \(m\ge5\). So the translate is negative.

## The sharper charge for an outsider

Let \(L\) now count all targets of \(X\) in that negative translate \(z-B\). If an outsider \(x\) has an overlap with \(z-b_a\) in the translate, write
\[
 x-(z-b_a)=b_i-b_j.
\]
The other targets in the translate have roots \(e_a-e_b\) relative to this anchor. Since \(x\notin z-B\) we have \(i\ne a\). By the rook rule another overlap can only be with \(z-b_j\), so the outsider has at most two overlaps with the \(L\) inside targets. If both exist, the two overlaps and the pair of inside targets use the *same* residual \(z-b_a-b_j\). At a residual with two inside targets and \(u\) such outsiders, the excess term \(\binom{r_y-1}{2}\) is at least \(u\). Hence each outsider costs at least \(L-1\): either it misses at least \(L-1\) cross pairs, or it misses \(L-2\) and spends one triple-reuse unit. Summing gives \(D\ge(m-L)(L-1)\). Because \(L\ge27m/32\) and \(m\ge5\), \(L-1\ge m/3\), yielding the stated stability bound.

## Exact next value

If \(m\ge64\) and \(D>m^2/64\) the claimed gap follows immediately. Otherwise let \(u=m-L\). If \(u=0\), all targets lie in one negative translate; pairwise intersections are the distinct residuals \(z-b_i-b_j\), with no triple reuse, so \(D=0\). If \(1\le u\le5m/32\), the function \(u(m-u-1)\) increases on the entire range and its minimum is \(m-2\).

For attainment, choose \(A\subset B\) of size \(m-1\), choose \(b_a\in A\) and \(b_j\notin A\), and choose \(b_i\notin\{b_a,b_j\}\). Use the targets \(z-A\) plus the outsider \(z-b_a+b_i-b_j\). It lies outside \(z-B\) by uniqueness of two-term sums. In the overlap graph it meets \(z-b_a\) and no other target, by the rook rule since \(i\ne a\) and \(b_j\notin A\). There is no triple reuse. Exactly \(m-2\) cross pairs are missing. This attains the gap for every such bank and can be translated to positive targets without altering the incidence.
