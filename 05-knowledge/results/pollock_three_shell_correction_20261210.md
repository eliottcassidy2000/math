# The third Pollock shell is a genuinely new local correction

**Proved for the balanced same-index-total local/real sieve.** In the first window with three simultaneous quadratic labels, the joint density for three consecutive labels depends periodically on \(M\bmod1386\) and varies from approximately \(0.00000890763\) to \(0.00012789836\). The smallest density occurs when the ternary primitive intersection is completely empty; only a descended origin can join. At 2 the answer is explicit, with a further parity split. This is a local/real sieve count, not integer representation or a comparison across index totals.

## 1. Inclusion–exclusion of intervals

Use [the preceding shell notation](cauchy_pollock_adjacent_shell_overlap_20261210.md): excess \(n=MA+B\), \(w(A)=A^{3/2}/\sqrt {10}\), and the real interval at label \(A\) is \([MA-w(A),MA+w(A)]\). Suppose \(M\le w(R)\le(3/2-\epsilon)M\) for fixed \(\epsilon>0\). For \(j=1,2\), let
\[
                 J_j=\int_0^R(2w(u)-jM)_+\,du .
\]
Intervals at distance at least three are disjoint. Lower and upper endpoints increase on the entire range in question for large \(M\), so whenever two labels at distance two overlap, the intermediate real interval contains their intersection. Thus the area for triples is the same \(J_2\) as for the distance-two pairs, up to \(O(R^{3/2})\) in translating the discrete interval lengths to integrals. A nonnegative real witness gives \(n\ge(2/3)MA\), so \(A\le3R/2\) inside the target interval and monotonicity excludes \(A\ge R+2\); the last shell and the one possible spillover contribute at most \(O(M)\) to the end correction.

Let \(\rho_{01}(M)\) be the known adjacent two-label density, \(\rho_{02}(M)\) the all-prime density of \((A,B),(A+2,B-2M)\), and \(\rho_{012}(M)\) the analogous three-way density of the translates \((A+j,B-jM)\), \(j=0,1,2\). Inclusion–exclusion now gives the count in \(0\le n\le MR\) as
\[
     \delta\frac{4R^{5/2}}{5\sqrt{10}}
           -\rho_{01}(M)J_1
           -\big(\rho_{02}(M)-\rho_{012}(M)\big)J_2
           +O_\epsilon(R^{5/2-1/72}).
\]
The preceding truncation argument applies without new estimates: translating and intersecting at most three density brackets at each prime increases bracket uncertainty by at most three, uniformly in \(M\). Monotone interval lengths give the same \(O(R^2)\) residue-class discrepancy. The explicit result here is the new \(\rho_{012}\); this formula defines the distinct distance-two density by its joint Haar test and evaluates its dyadic factor when \(M\) is even below.

## 2. Exact two-adic three-label rule

Write \(\mu_2=46/93\) for the single-label dyadic density. The two odd outer labels cannot both hold: the required parities of \(B\) differ by 1 under \(A\mapsto A+2\), whereas \(B\mapsto B-2M\) preserves parity. Thus the labels must be even--odd--even. At the label congruent to \(2\bmod4\), the cubic coordinate is even by [the exact dyadic moment chart](pollock_joint_moment_dyadic_complete_20261210.md). At the other even label this forces the all-even descent \((4a,8b)\). The middle odd label then forces the position of that descent: first if \(M\) is even, last if \(M\) is odd.

If \(M\) is even, write the first pair as \((4a,8b)\). At the last pair \((4a+2,8b-2M)\), every even \(a\) passes the regular rule. An odd \(a\) instead needs the singular \(A\equiv6\bmod8\) rule; it passes exactly when \(a\equiv -M-1\bmod4\). The single-label support on \(a\) odd gives measure \(1/8\) to each such odd class. The factor is therefore \((\mu_2-1/8)/32\).

If \(M\) is odd, write the last pair as \((4a,8b)\). At the first pair \((4a-2,8b+2M)\), every even \(a\) passes the regular rule. For odd \(a\), set \(W=2a-1,\ H=4b+M\) and solve \(Wu-10u^3=H\) by the isometry of the singular chart. Let \(S=(W-5u^2)/4\). The inherited odd-label condition is \(b\equiv(a-1)/2\bmod2\). Using \(H=(4S-5u^2)u\) and \(2(a-1)=4S+5u^2-1\), this is precisely
\[
                             u\equiv -5(M+4)\pmod8 .
\]
For fixed odd \(a\), the isometry sends the allowed \(H\) class onto this fixed \(u\) class. At fixed \(u\), odd \(a\) makes \(S\) Haar uniform. Three-square failure has measure \(\sum_{k\ge0}4^{-k}/8=1/6\). So the odd-\(a\) sector contributes \(5/6\) of its mass \(1/4\), and the factor is \((\mu_2-1/24)/32\).

In summary, the three-label two-adic factor is \(275/23808\) for even \(M\) and \(337/23808\) for odd \(M\). The distinction comes from a three-square obstruction after a parity-dependent choice of the descended endpoint, not from treating the endpoints independently.

## 3. Odd factors, extrema, and the next missing calculation

At each odd prime there is at most one descended origin among the three translates, since the quadratic labels are distinct modulo the prime. With \(q=9\) at 3 and \(q=p\) at other primes, count \(c\) successes in the three primitive bands, and \(e\) possible choices of descended origin whose other two translates meet their primitive bands. The factor is \(c/q^2+e\mu_p/p^5\), in the notation of the preceding shell proof. In particular at 3,
\[
             (c,e)=
             \begin{cases}(0,3)&3\mid M,\\(3,0)&3\nmid M;\end{cases}
\]
at 5 it is \((13,0)\) and at 13 it is \((157,0)\); at \(19,23,47\) it is \((p^2-3,3)\). The [integer replay](../../04-computation/experiments/pollock_three_shell_local_20261210.js) lists the 7- and 11-tables from the primitive predicates and compares exact rational products over one period. The minimum is attained at \(M\equiv78\) and the maximum at \(M\equiv49\) modulo 1386 (not necessarily unique).

The distance-two dyadic pair factor includes even--even cases without an intervening odd gate. For odd \(M\) a three-square residue can therefore be correlated with another possibly singular chart. Keeping that distinction avoids the invalid shortcut of using two adjacent pair factors to approximate the triple.

## 4. The distance-two dyadic correction at even \(M\)

The odd outer labels never coexist, so one even endpoint descends from \((4a,8b)\). When it is the first endpoint, the other label is \((4a+2,8b-2M)\); the preceding even-\(M\) triple derivation did not otherwise use the middle label, so this orientation contributes \((\mu_2-1/8)/32\).

When the descent is at the last endpoint, the initial label is \((4a-2,8b+2M)\). If \(a\) is odd, its regular condition \(B\equiv 2(a-1)\bmod4\) is automatic. If \(a\) is even, that condition fails and the singular \(A\equiv6\bmod8\) rule instead requires \(2M\equiv2a\bmod8\). Thus this orientation contributes \((1/4+\nu_{M\bmod4})/32\), where \(\nu_j\) is the single-label mass on \(a\equiv j\bmod4\). The dyadic chart gives
\[
 \nu_0=1/8+\mu_2/32,\qquad \nu_2=\mu_2-1/4-\nu_0 .
\]
The first term of \(\nu_0\) is the odd-cubic regular branch and the second is all-even descent. Hence the distance-two dyadic pair factor is \((33\mu_2/32+1/4)/32\) for \(M\equiv0\bmod4\) and \((63\mu_2/32-1/4)/32\) for \(M\equiv2\bmod4\). At the odd primes the pair factor again uses two primitive tests plus at most one descended origin, now at shift \((2,-2M)\). The remaining odd-\(M\) dyadic pair direction with initial descent is not included in these formulas.
