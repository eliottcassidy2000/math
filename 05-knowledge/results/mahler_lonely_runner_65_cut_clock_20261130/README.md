# Lonely Runner and Mahler: sharp local margins, source size, and a limit of circular cuts

November 30, 2026. Connects the [Mahler carry interface](../mahler_carry_interface_20261014i.md), the [exact rational-base prefix/runner theorem](../../../01-canon/theorems/THM-3848-rational-base-prefix-atom-tree-and-lonely-runner-separation.md), and the [square-sum cut hierarchy](../aliquot_root_contacts_square_cut_hierarchy_20261130/CUT_HIERARCHY.md). The results below do not settle Mahler's original Z-number question or the unrestricted Lonely Runner conjecture.

## 1. The same relation, two different safe arcs

Put \(\lambda=3/2\). For \(v_i=2^{m-i}3^i\), \(0\le i\le m\), the fractional parts \(x_i=\{v_i t\}\) obey \(3x_i-2x_{i+1}\in\mathbb Z\).
The inherited exact Lonely Runner value for this row, \(m\ge1\), is \(2/5\). If all parts lie in \([2/5,3/5]\), the adjacent expression is between 0 and 1, and the two integer cases force the endpoints to alternate. A clock of denominator five with \(2^m t\equiv\pm2/5\bmod1\) realizes this; \(\gcd(v_0,v_m)=1\) forces denominator five at any optimizer. Thus the optimum uses **both sides of \(1/2\)**.

In Mahler's one-sided window \(I_\delta=[\delta,1/2-\delta]\), with \(\delta>0\), the only possible local relation is
\[
 x_{i+1}=\lambda x_i-\tfrac12 b_i,\qquad b_i\in\{0,1\}.
\]
The allowed branch is unique if it exists: \(b_i=0\) for \(x_i<1/3\), and \(b_i=1\) for \(x_i>1/3\); the equality cannot stay in the window. This studies the *local* fractional orbit, before requiring a single ordinary real source \(\alpha\) with \(x_i=\{\alpha\lambda^i\}\).

**Two exact margins.**
1. The greatest \(\delta\) allowing any infinite local orbit is \(11/130\), witnessed by the cycle \(8,12,18,27\) divided by 65. For \(\delta>11/130\) there are not even arbitrarily long finite local prefixes.
2. The supremum of \(\delta\) allowing a non-eventually-periodic local orbit is \(16/195\). It is not attained. For **every** \(\delta\ge16/195\), any infinite local orbit is eventually that same four-cycle. Consequently no **positive real** source can keep all sufficiently late fractional parts in \(I_{16/195}\). This is a symmetric-window result; compare the general interval-width theorem of [Flatto, Lagarias and Pollington](https://matwbn.icm.edu.pl/ksiazki/aa/aa70/aa7023.pdf). It does not exclude confinement to the whole of \([0,1/2)\) in [Mahler's problem](https://doi.org/10.4171/DMS/8/39).

## 2. The two return branches and the sharp boundary

A confined infinite orbit must use infinitely many \(1\) branches, since repeated multiplication by \(\lambda\) cannot remain in \(I_\delta\). Just after a \(1\) branch its low value \(y\) lies in \([\delta,U_\delta]\), \(U_\delta=1/4-3\delta/2\). If there are \(k\) zeros before the next one, then the high value \(\lambda^k y\) lies in \([(1+2\delta)/3,1/2-\delta]\), and the next low is
\[
 F_k(y)=\lambda^{k+1}y-\tfrac12 .
\]
For \(\delta>1/10\), \(U_\delta<\delta\), already impossible. For \(\delta\in[16/195,1/10]\), \(k\le2\) is impossible because \(\lambda^2 U_\delta<(1+2\delta)/3\), and \(k\ge5\) is impossible because \(\lambda^5\delta>1/2-\delta\). Both comparisons hold at the lower endpoint and only strengthen above it. Thus only \(k=3,4\) are possible.

Write \(y_*=8/65\), the fixed point of \(F_3\). An \(F_4\) step produces \(F_4(y)\ge F_4(16/195)=y_*\). From \(y\ge y_*\), another \(F_4\) step is impossible because \(\lambda^4 y_*>1/2\); an \(F_3\) step preserves \(y\ge y_*\). All subsequent returns must be \(F_3\). Without any \(F_4\) step the same is already true. Since \(F_3\) expands away from its fixed point, an infinite bounded tail must start this run exactly at \(y_*\). The largest value in its cycle is \(27/65\), and \(1/2-27/65=11/130\). Compactness proves the finite-prefix upper statement: a nested sequence of admissible finite-coordinate sets in \(I_\delta^{\mathbb N}\) would give an infinite orbit (the local relation with either bit is closed).

**Sharpness at \(16/195\).** Let \(\delta_0=16/195\), \(A=\lambda^4\), \(B=\lambda^5\). The return made of one \(F_4\) followed by \(\ell\) copies of \(F_3\) has fixed point
\[
 y_\ell=\delta_0+\frac{\delta_0-y_*}{A^\ell B-1},
\]
increasing to \(\delta_0\) from below. Given \(0<\delta<\delta_0\), choose \(\ell\) large so \(y_\ell>\delta\). On \(J=[y_\ell,y_{\ell+1}]\) the inverses of \(F_3^\ell F_4\) and \(F_3^{\ell+1} F_4\) are contractions fixing respectively the left and right endpoints. They carry \(J\) to disjoint subintervals, since their two slopes sum to less than one. Hence every infinite binary sequence selects an orbit of return blocks. Along a chosen block, \(F_4(y)=y_*+(y_{\rm next}-y_*)/A^\ell\) or the analogous expression with \(\ell+1\); intermediate lows are between \(y_{\rm next}\) and \(y_*\). All highs are at most \(\lambda^4\delta_0=\lambda^3 y_*=27/65\), and all lows are at least \(y_\ell>\delta\). The zero transitions before each high stay below \(1/3\), being at most \((27/65)/\lambda=18/65\). The high itself is at least \(1/3\) because its next low is positive. Thus the blocks are physical local orbits, not unchecked branch words. Choose a non-eventually-periodic block sequence; the gaps between successive \(F_4\) returns encode its bits, so the fractional orbit is non-eventually-periodic.

## 3. The carry guard is exactly a height cost on the four-cycle

Every finite local prefix has a positive real lift, but its source grows with the prefix in the periodic case. Write \(\alpha=N+x_0\). Then the integer parts must follow
\[
 2N_{i+1}=3N_i+b_i .
\]
A finite word of length \(L\) picks exactly one \(N\bmod 2^L\): the \(L\)-step numerator is \(3^L N+C\), and its divisibility by \(2^L\) is equivalent to every step being integral by stripping off the first step and inducting. Add a large enough multiple for positivity.

At \(x_0=8/65\) the four-bit word is \(0001\), and \(K\) repeats impose \(65N+8\equiv0\bmod16^K\). One quick derivation is \(\alpha\lambda^{4K}-8/65\in\mathbb Z\) with \(\alpha=N+8/65\), using \(81^K\equiv16^K\bmod65\); conversely the congruence is the unique correct carry class. Thus the least positive \(\alpha\) realizing the first \(4K\) steps is exactly
\[
 \frac{16^K}{65}\begin{cases}
 8,&K\equiv0\bmod3,\\
 33,&K\equiv1\bmod3,\\
 63,&K\equiv2\bmod3.
 \end{cases}
\]
Indeed \(65\alpha=16^K j\), with \(j\) the least positive residue of \(8\cdot16^{-K}\bmod65\); \(16^3\equiv1\bmod65\). The factors \(5,13\) of 65 give an arithmetic clock, not a coincidence of labels. The ordinary source cannot be held fixed at infinite \(K\). Starting at an earlier preperiod does not help: the positive clock can be restarted at its later \(8/65\) phase. This explains the failure of source stabilization despite existence of every finite length, as in the earlier carry work. It also fixes the order of the quantifiers: local nonperiodic examples below \(16/195\) are **not** claims about a single real clock.

## 4. Why the square-sum cuts cannot all come from a single circular clock

For a graph whose vertices are placed on a circle, a uniformly rotating diameter cuts an edge with probability twice the shorter circular separation of its endpoints, in turns. In the [cut hierarchy](../aliquot_root_contacts_square_cut_hierarchy_20261130/CUT_HIERARCHY.md), let \(M=2^j\). A vertex is \((u,b,c)\) with \(u\) taking \(M\) values. Within a \(c\)-sheet the graph is \(K_{M,M}\) minus a matching (parts distinguished by \(b\)). Across \(c\)-sheets, the two pairs for the same \(u\) make a complete \(K_{2,2}\), with no other cross edges.

The independence number is exactly \(M+1\) for \(M\ge4\). If an independent set uses both \(b\) parts within a sheet, it consists there of exactly two sites of the same \(u\). If only one sheet does this, the other can use at most \(M-1\) remaining addresses in a single part; if both do so there are only four sites. If neither does, the address sets are disjoint across the two sheets, giving at most \(M\). One double site and \(M-1\) single sites attain the bound. The translates of a largest independent set give fractional chromatic number \(4M/(M+1)\), by averaging and the matching counting lower bound. The four colors \((b,c)\) show ordinary chromatic number four.

If a circular marking had minimum edge separation \(\rho\), a sliding open arc of length \(\rho\) would always select an independent set. Integrating occupancy gives \(4M\rho\le M+1\). Thus the worst-edge coverage of a rotating diameter is at most \((M+1)/(2M)\), tending to \(1/2\). At 32 sites this is only \(9/16\), whereas the binary cut bank covers every edge with probability \(10/13\); the gap widens toward \(3/4\) versus \(1/2\) through the hierarchy. This is not a limit on arbitrary cut mixing, only on one circular marking and uniform rotation. The Lonely Runner interval geometry genuinely transfers as a cut mechanism, but cannot replace the binary certificate on these concrete examples.

[The near-perfect scaling note](../near_perfect_dyadic_scaling_20261130/README.md) supplies a parallel lesson: an affine law can be exact while its repeated markers need extra guards. There the repeating formula \(q_{k+1}=2q_k+3\) needs primality; here it is the entire compatible integer-source residue that must stabilize. No reduction of prime generation to the Mahler or runner problems is asserted.

Run node verify.js for the exact rational return comparisons, source congruences, and small-instance independence cross-checks.
