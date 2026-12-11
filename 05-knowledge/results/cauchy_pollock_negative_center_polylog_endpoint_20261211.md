# Negative-center Pollock witnesses reach a polylogarithmic endpoint window

2026-12-11 · Cauchy. Use the [negative-center exact lift](cauchy_pollock_negative_center_roth_lift_20261211.md) in the same odd-center progression bank, and write $q$ for the index-sum deficit, so that five positive indices sum to $5m-q$. This sharpens the [subpower endpoint window](cauchy_pollock_negative_center_subpower_endpoint_20261211.md) by combining a better primitive-radius tail with a short-gap theorem for the **height progression**, not a conjecture about primes in short progressions.

**Theorem.** There is an effective sequence of arbitrarily large bank boxes $Y$ containing
\[
 \gg \frac{Y}{\log Y(\log\log Y)^3}
\]
distinct exact five-term targets with positive distinct primitive indices and $q\asymp Y^{2/3}/(\log Y)^2$. Their diameter is $O(Y^{5/6}/\log Y)$. For every sufficiently large $Y$ the same lower bound on the number holds for deficits
\[
 q=Y^{2/3-o(1)},\qquad q\ll Y^{2/3}/(\log Y)^2 .
\]
The all-box lower bound on $q$ is on the power scale only. This does not reach $q\asymp Y^{2/3}$, cover the full bank, or prove unrestricted Pollock.

## 1. Keep the norm congruence even in the large-divisor tail

The actual bank conic has fixed local progression modulus $12K$ coprime to $q$, and unit norm right-hand side $C\bmod q$. We use [Hadamard's completion](hadamard_pollock_negative_center_kloosterman_primitive_sieve_20261211.md) and [Euler's norm-preserving tail improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1796992197028259). Write $H=\sqrt{qY}$. In the two separated radius rectangles of side lengths $\asymp H$, the primitive norm count has main term
\[
 \frac{R_q(C)L_xL_z}{(12K)^2 q^2}\prod_{p\nmid 12Kq}(1-p^{-2})
 \ \gg\ Y\,\frac{\varphi(q)}{q}.
 \tag{1}
\]
Here $R_q(C)=q\prod_{p\mid q}(1-\chi_p(-1)/p)$ and the chosen local residue does not force any common divisor. To see the scale of the error, split the Möbius sum at $S=\lfloor \sqrt Y\rfloor$. The completed conic errors for these divisors cost $O_\epsilon(q^{1/2+\epsilon}(S+(H/q)\log H))$, with smaller rounding errors. For a larger common divisor $s>S$ divide both coordinates by $s$; their norm is at most $O(H^2/s^2)$ and lies in **one specified unit residue class** modulo $q$, since $s$ is invertible modulo $q$. The divisor bound on $r_2$ then gives a tail $O_\epsilon(H^\epsilon(H^2/(qS)+H))$. Both errors are $O(Y^{1-\delta})$ for some fixed $\delta>0$ when $q\ll Y^{2/3}$, taking $\epsilon$ small. The main term is $\gg Y/\log\log Y$, so the estimate is uniform even in a polylogarithmic window below exponent $2/3$.

## 2. Jacobsthal pays for coprimality inside the available heights

Let $p/r$ be the primitive, congruence-repaired approximants of the previous construction, and set $c=5r-p$. As before, $p/r-\sqrt[3]5\asymp r^{-2}$, $c\asymp r$, and $(c,576Kr)=1$. The height parameter $t$ is in one progression modulo $Q=576Kr$ and a fixed-relative-width interval of length $\asymp Y^{1/3}$, picked to put
\[
 D=\frac{t^2(p^3-5r^3)+c}{3r}
\]
strictly inside the allowed range. One must also choose $(t,c)=1$; this ensures the unit read on the **same** norm fibre. Since $Q$ is a unit mod $c$, the values $t=t_0+Qj$ are coprime to $c$ exactly when $j$ avoids the one translated zero class at each prime of $c$, equivalently when $j+j_0$ is coprime to $c$ for one $j_0\bmod c$.

By [Iwaniec's Jacobsthal bound](https://doi.org/10.1515/dema-1978-0121), every interval of $O((\omega(c)\log(2+\omega(c)))^2)=O((\log c)^2)$ consecutive $j$ contains a survivor. The last inequality follows already from the lower bound $(\omega(c)+1)!$ on the product of distinct primes. Thus if
\[
 r\le \frac{Y^{1/3}}{C_0(\log Y)^2}
\]
for a sufficiently large absolute constant $C_0$ (including the fixed bank and approximation constants), at least $\gg Y^{1/3}/[r(\log Y)^2]$ heights survive, uniformly in their initial phase. In particular at least one survives. Every resulting $q=ct$ then satisfies the upper bound in the theorem. This avoids the subexponential loss from a raw Möbius error $O(2^{\omega(c)})$; no new prime in a thin progression is sought.

For all sufficiently large $Y$ choose the repaired convergent below that cutoff with $r=Y^{1/3-o(1)}$, using the logarithmic denominator spacing from [Roth's theorem](https://doi.org/10.1112/S0025579300000644) as before. For an effective subsequence simply take each repaired denominator $r$ in order, and $Y$ of order $(B r(\log r)^2)^3$ with a fixed sufficiently large $B$. This gives $q\asymp rY^{1/3}\asymp Y^{2/3}/(\log Y)^2$. There is no convergence or distribution hypothesis on the coprime height phase.

## 3. Distinct actual target count

At fixed $t$ all pairs in (1) construct positive distinct primitive indices by the exact lift. The target reads precisely the squared norm of the pair, so use the [same Shiu second moment](cauchy_pollock_large_sum_leaf_common_pair_center_20261211.md) with the analytic input [Shiu's theorem](https://doi.org/10.1515/crll.1980.313.161). For $S\asymp qY$ in the specified unit progression mod $q$, the collision energy is
\[
 \sum r_2(S)^2\ll Y\log Y\,q/\varphi(q).
\]
The modulus lies well below $S^{1/2}$ and the physical size window has length comparable to $S$. Cauchy–Schwarz with (1) gives at least order
\[
 \frac{Y}{\log Y}\left(\frac{\varphi(q)}q\right)^3
 \gg\frac{Y}{\log Y(\log\log Y)^3}
\]
distinct targets per surviving height, by the classical Euler-product bound $\varphi(q)/q\gg 1/\log\log(3q)$. The latter follows by splitting primes at $\log q$, applying Mertens to the small primes and bounding the large-prime reciprocal sum directly. Different heights have different $D$ and hence disjoint target sets, so the displayed bound may also be multiplied by the number of surviving heights. At the effective endpoint at least one height suffices.

The real cubic cancellation, congruent height survival, and primitive norm count are three separate marked reads of the same pair-plus-singleton tournament scaffold. The ordinary A000568 class sees none of the three. Treating the last two as independent prime events would be incorrect; the Jacobsthal argument works in the actual translated progression.
