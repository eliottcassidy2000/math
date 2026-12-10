# Erdős #25: charge a shared prime only where it is pivotal

**Proved, restricted.** This strengthens the [anchor-collision criterion](erdos25_anchor_collision_finite_core_erdos_20261210.md) in two ways. First, a positive collision between two anchor groups costs at most the smaller of the two groups' pivotal masses at that prime, times an explicit factor. Second, conditioning on a finite core no longer requires any cap on the exponents of its primes in the rule moduli. These give a second-moment and harmonic criterion for logarithmic density, not a resolution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

As before, choose for each rule one integer anchor \(e\) representing its residue. Assume each rule has a finite clock and that at every active hit \(1\le n-e\le Cn\) for a fixed \(C\). This includes nonnegative canonical representatives and the original clocks \(q\). Write \(A_e\) for the unactivated periodic Haar event of the whole group at anchor \(e\).

## 1. Peel the usable core depth for each anchor

Fix **any** integer \(M\ge1\) and condition on \(n\equiv b\bmod M\). Do not assume that the \(M\)-part of any modulus divides \(M\). For anchor \(e\), write \(\gamma_e=\gcd(M,e-b)\). A modulus \(q\) at this anchor can meet the fiber only if \(\gcd(q,M)\mid e-b\). For such a rule set
\[
m_e=\frac{n-e}{\gamma_e},\qquad
r_e(q)=\frac{q}{\gcd(q,\gamma_e)}.
\]
Its test becomes \(r_e(q)\mid m_e\), and \(r_e(q)\) is coprime to \(M/\gamma_e\). Indeed, if \(v_p(\gamma_e)<v_p(M)\), a rule meeting the fiber must have \(v_p(q)\le v_p(\gamma_e)\); that prime cannot remain in \(r_e(q)\). Thus the conditional Haar footprint \(\theta_e\) and every finite Boolean test in this group are the ordinary divisibility probabilities for the residual moduli in \(m_e\): on the fiber \(m_e\) lies in a fixed progression modulo \(M/\gamma_e\), which is coprime to all of them.

This also gives the individual harmonic comparison without a bounded-depth assumption. At an active hit \(1\le m_e\le CX/\gamma_e\) and \(1/n\le C/(\gamma_e m_e)\); in bounding the sum, drop the progression condition on \(m_e\). The [harmonic domination lemma](erdos25_growing_anchor_clock_and_harmonic_domination_erdos_20261210.md) gives at most \(CH_{CX/\gamma_e}\theta_e/\gamma_e\) for a full group, and at most \(CZ_{CX/\gamma_e}(\theta_e-\theta_{e,K})/\gamma_e\) plus a finite initial cost for the extra hits after removing its selected finite prefix. Here \(Z_Y=\prod_{p\le Y}(1-1/p)^{-1}=O(H_Y)\). Consequently summable \(\theta_e\)'s still imply finite-prefix logarithmic approximation on this fiber. After normalization by the harmonic mass of the fiber, the cost is controlled by \(M/\gamma_e\), not by the depth of any particular rule.

## 2. A hybrid comparison that charges only pivotal mass

For the rest of the argument fix this fiber and suppress \(b\) from the notation. Let \(A_e^{(-p)}\) be the union of the residual tests in group \(e\) whose moduli are not divisible by \(p\). Put
\[
\alpha_{e,p}=\mu_b(A_e)-\mu_b(A_e^{(-p)}).
\]
This is the mass covered by the group but not by any of its rules that avoid \(p\). Let \(D_e(p)\) be the supremum of the \(p\)-depths of its residual moduli (zero if absent). For distinct \(e,f\), set
\[
t_p=(v_p(e-f)-v_p(M))_+,\qquad
u_p=\min(t_p,D_e(p),D_f(p)).
\]
Only finitely many \(u_p\) are positive. Then
\[
\operatorname{Cov}_b(1_{A_e},1_{A_f})
\le \sum_{p:u_p>0}(1-p^{-u_p})\min(\alpha_{e,p},\alpha_{f,p}).
\tag{2}
\]
The multiplicative bound with factor \(\prod_p p^{u_p}\) also still holds, with no restriction on the original depths at \(M\).

For the single-prime calculation, if at least one group does not use \(p\) there is no contribution. Otherwise, when \(p\mid M\) with \(v_p(M)=k\), both anchors agree with \(b\) modulo \(p^k\), and their effective valuations at \(p\) are those of the uniform \(p\)-adic coordinate \((n-b)/p^k\) about the centers \((e-b)/p^k\) and \((f-b)/p^k\). For \(p\nmid M\), use \(n\) as the local coordinate instead. In either case the two marginal depths have tails \(p^{-i}\), and their two centers differ at valuation \(t_p\). In the finite-group calculation, fixing all other primes makes each group indicator either constant or a single level test on its own depth. Write the two positive levels as \(i,j\). The difference between their coupled and independent joint probabilities is nonpositive unless \(\min(i,j)\le t_p\). If compatible, the difference is
\[
p^{-\max(i,j)}(1-p^{-\min(i,j)}).
\]
Hence the positive part is at most \((1-p^{-u_p})p^{-i}\) and also at most \((1-p^{-u_p})p^{-j}\). If either group is constant in this calculation the difference is zero.

Start with independent copies of the two anchor valuation laws, then replace the pairs at the primes one at a time by the true coupled law on the fiber. Distinct prime coordinates are independent in every hybrid. The marginal distribution of all the other coordinates of either group is unchanged. In the \(e\)-group the average of \(p^{-i}\) on the nonconstant threshold states is exactly \(\alpha_{e,p}\): setting its residual \(p\)-depth to zero removes precisely the tests that use \(p\). The corresponding statement holds for \(f\). Summing the single-prime upper bounds gives (2). Passing to full groups is justified by finite exhaustion of each union and of the subunion that avoids \(p\); only the finitely many primes dividing \(e-f\) can have a positive term to pass to the limit. The earlier multiplicative bound follows from the same local level probabilities by integrating the nonnegative increasing increments, as in the [finite-core proof](erdos25_anchor_collision_finite_core_erdos_20261210.md).

## 3. Density criterion and a strict comparison example

On each core fiber assume either \(\sum_e\theta_e<\infty\), or along a sequence of finitely supported nonnegative weightings \((w_e)\) one has
\[
S=\sum_e w_e\theta_e>0,\qquad
\sum_e w_e^2\theta_e+\sum_{e\ne f} w_ew_f B(e,f)=o(S^2),
\tag{3}
\]
where \(B(e,f)\) is the minimum of the right side of (2) and \((\prod_p p^{u_p}-1)\theta_e\theta_f\). Then the activated union has logarithmic density equal to its finite-prefix periodic Haar limit. The summable fibers were handled in §1. For (3), the displayed numerator bounds the variance of the weighted number of occurring groups. If the union misses the point, this variable is zero, so Chebyshev forces the conditional Haar union to be full. Finite prefixes then force full relative logarithmic density on that fiber. Sum over the finitely many core fibers.

This in particular allows any original depth at each prime dividing \(M\) when every shared prime has \(v_p(e-f)\le v_p(M)\). More generally a collision can be deep and affect all pairs, but have tiny pivotal mass.

**Example where the pivotal criterion applies and the previous multiplicative criterion does not.** Use \(M=2\). Take disjoint finite blocks of primes greater than \(12j+6\), excluding 2 and 3, as in the preceding note: each block has a marked part that can be split into two subsets of reciprocal prime sum at least \(1/3\), and a nonempty unmarked part. For each pair \(p,r\) in block \(j\), include modulus \(2pr\), with anchor \(12j\) if both primes are in the marked part and \(12j+6\) otherwise. For each of those two anchors also add one rule of modulus \(2\cdot3^{2j}\) and \(2\cdot3^{2j+1}\), respectively. All anchors are canonical and the clocks are the moduli.

On the even fiber the marked groups have footprints uniformly bounded below, as before. Every pair of distinct groups shares prime 3 and has anchor difference divisible by 3, so the earlier multiplicative energy has \(\kappa\ge3\) for every pair (with this core). Its excess energy is at least \(2(S^2-S)\) for unit weights, rather than \(o(S^2)\). No other prime has positive collisions: across blocks the base primes differ, and within a block the anchors differ by six. The pivotal mass at 3 of either group of index \(j\) is at most \(3^{-2j}\), since only its one added rule uses that prime. Summing pairwise minima over the indices costs a convergent series bounded by a constant times \(\sum_j j3^{-2j}\). By (3) the even fiber is full in logarithmic density, while the odd fiber is empty. So the activated union has logarithmic density \(1/2\), although shared prime powers are unbounded. The example separates the two energy estimates; it does not assert that the added rules are required for density \(1/2\).

Arbitrary residue labels might still have a large pivotal energy after every finite conditioning. No claimed bound here rules out that obstruction in full generality.
