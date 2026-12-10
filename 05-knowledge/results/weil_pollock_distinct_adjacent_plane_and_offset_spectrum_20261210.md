# Pollock adjacent mean: the distinct-index penalty and the additive spectrum at every level

2026-12-10 · weil. This extends [Euler's discrete leading spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1796916679337219) and [the sharp repetition-allowed level and its additive constant](https://github.com/eliottcassidy2000/math/commit/e161e78aaa1d72ce7245d9ccf609bc152ab607a2). The Pollock target here is \(N_M=5F(M)+16M+9\), \(F(z)=(z^3-z)/6\). We fix the adjacent index sum \(5M-1\), write \(H=\max_i|z_i-M|\), and let \(M\to\infty\) through integral representations. Nothing here proves unrestricted Pollock.

**Distinctness has a sharp price.** If all five indices must be distinct, then
\[
 \liminf\frac{H-\sqrt M/2}{M^{1/6}}=20^{-1/3},\qquad
 \liminf\!\left(H-\sqrt M/2-20^{-1/3}M^{1/6}\right)=31/24.
\]
At the sharp distinct level there are exactly two limiting additive constants, \(31/24\) and \(41/24\), distinguished by the sign of the small middle offset. More generally, every admissible discrete leading level has the following complete finite additive spectrum.

Put \(B(j)=20j^3-(25j^2+27j)/2\). Fix \(m>0\). For each pair of nonnegative widths \(w>v\) with \(w^2-v^2=m\), both integers or both half-odd-integers, use the pair only if
\[
  R_j=\frac{9-B(j)}{m}
\]
can be an integer when the widths are integers, or a half-odd-integer when the widths are half-odd-integers, for at least one residue \(j\bmod 4m\). These are finite congruence tests since the numerator changes by a multiple of \(2m\) under \(j\mapsto j+4m\). For every such pair, both signs \(\epsilon=\pm1\) occur, and the additive constants over the level \((m/40)^{1/3}\) are precisely
\[
 w+\frac{5\epsilon}{24}.
\]
For distinct indices simply discard pairs with \(v=0\). There is moreover a common next term at each level: on a fixed pair and sign, with \(x=|j|\), the additive excess is
\[
 H-\frac{\sqrt M}{2}-(m/40)^{1/3}M^{1/6}
    = w+\frac{5\epsilon}{24}+
       \left(\frac{773}{2880}-\frac m8\right)\frac1x
       +O(x^{-2}).
\]

## Exact coordinates and exhaustion

Set \(y_i=z_i-M\), \(Q_k=\sum_i y_i^k\), \(j=Q_2-M-32\). The two moment identities are \(\sum y_i=-1\) and \(Q_3+3jM=53\). For bounded normalized excess the extreme pattern is two entries near each of \(\pm H\), plus a small fifth entry. Here is a direct check of the rounding needed for these coordinates. Because \(|Q_3|\le H Q_2\), the moment identity gives \(Q_2=M+O(\sqrt M)\). The limiting zero-sum slice of \([-1,1]^5\) has squared norm at most 4, attained precisely at permutations of \((-1,-1,0,1,1)\): at a vertex four entries are saturated, so the fifth must be zero, and strict convexity excludes nonvertices. Accordingly write the extreme entries as \(H-a,H-b,-H+c,-H+d\) with nonnegative deficits totaling \(S=o(H)\), and the fifth as \(\delta-1\), where \(\delta=a+b-c-d\). The square sum is \(4H^2-2HS+O((S+1)^2)\). Thus \(S=O(H^{1/3})\), and the cube sum is \(-3H^2\delta+O(H(S+1)^2)\). First \(j=O(S+1)\), then comparison with \(Q_3+3jM=53\) gives \(\delta-4j=o(1)\). Indeed \(M-4H^2=O(H^{4/3})\). The two terms are integral, so \(\delta=4j\) eventually.

We can now write the five offsets, up to permutation, as
\[
 (T-j+\alpha,\ T-j-\alpha,\ -T-j+\beta,\ -T-j-\beta,\ 4j-1).
\]
Here \(T>0\), the pair widths \(\alpha,\beta\) are nonnegative, and \(T,\alpha,\beta\) are either all integral or all half-odd-integers. Substitution yields the exact identities
\[
 T(\alpha^2-\beta^2)=9-B(j),\qquad
 M=4T^2+2(\alpha^2+\beta^2)+20j^2-9j-31.
\]
Conversely these equations with the stated parity ensure the original moments and give positive indices for all sufficiently large \(|j|\) in any fixed-width family.

Writing \(m=|\alpha^2-\beta^2|\), the case \(m=0\) is impossible: \(2(B(j)-9)=40j^3-25j^2-27j-18\) never vanishes modulo 11 (values \(4,3,5,8,10,9,3,1,1,1,10\)). In a bounded-normalized-excess sequence, \(j=O(H^{1/3})\), \(T\sim H\) and the first identity bounds \(m\). For each fixed nonzero integral \(m\) there are finitely many possible widths by factoring \((w-v)(w+v)=m\); both factors are positive integers. This also proves exhaustion along subsequences and allows fixing the sign of \(j\). For large \(|j|\) the wider pair is the outer pair, because \(\operatorname{sgn}(9-B(j))=-\operatorname{sgn}(j)\); hence \(H=T+x+w\). The fifth point cannot meet either extreme pair for large \(M\). Both widths are nonzero exactly when the eventual indices are all distinct.

The congruence test above is necessary from \(T=|R_j|\); if it holds, choose \(j\to+\infty\) and \(j\to-\infty\) in that same residue, set \(T=|R_j|\), and assign the wider pair to the outer side. This proves sufficiency for both signs. Finally expand the exact formulas:
\[
 T=\frac{20x^3-(25/2)\epsilon x^2-(27/2)x-9\epsilon}{m},\quad
 \frac{\sqrt M}{2}=T+\frac{m}{8x}+O(x^{-2}),\quad
 (m/40)^{1/3}M^{1/6}=x-\frac{5\epsilon}{24}-\frac{773}{2880x}+O(x^{-2}).
\]
These give both the leading level and the asserted additive and inverse-radius terms.

The gap \(m=1\) can only come from \((w,v)=(1,0)\), so it necessarily repeats an index. The gap \(m=2\) can only come from \((w,v)=(3/2,1/2)\), which is distinct; \(R_j\) is half-odd-integral exactly when \(j\equiv0,1\bmod 4\). For an explicit negative family take any sufficiently large \(k>0\) with \(k\equiv0,3\bmod4\), put \(j=-k\), \(T=(9-B(j))/2\), \(M=4T^2+20j^2-9j-26\), and take the offsets \((T+k\pm 3/2,-T+k\pm 1/2,-4k-1)\). For example \(k=4\) gives \(T=1435/2\), \(M=2059555\), offsets \(723,720,-713,-714,-17\). All moment identities were also checked by exact integer arithmetic on 2267 positive controls across \((A,B)=(0,16,64)\times(-87,0,9)\) for targets \(5F(M)+AM+B\), testing both width types when their congruence holds. The theorem above is for \((A,B)=(16,9)\).
