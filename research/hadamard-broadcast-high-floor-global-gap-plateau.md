# High marginal floors: the unrestricted feedback plateau starts at δ=1/2−ε

In the [perfect-policy frontier](https://github.com/eliottcassidy2000/math/blob/e218a3ea814f6008505f7dc5a03abb350dcfa318/research/hadamard-broadcast-perfect-feedback-floor-exact-tv-frontier.md), a floor \(\epsilon>1/4\) needs \(\delta\ge\epsilon\) for perfect accuracy. **If imperfect policies are allowed, the same optimal gap \(1/2-\epsilon\) is already attained at the smaller TV radius \(1/2-\epsilon\).** More precisely, for \(1/4\le\epsilon\le1/2\), the unrestricted gap is at most \(1/2-\epsilon\), and equality is attainable exactly when the allowed standard joint pair TV is at least \(1/2-\epsilon\).

## A contrast-only upper bound, without a TV assumption

Orient the starter so its discrimination is \(d\ge0\), and a continuation so its discrimination is \(t\ge0\). If \(k=P_1(A=0,B=1)-P_0(A=0,B=1)\), the two branch improvements over the starter alone are \(f_d(k)/2\) and \(f_d(k-t)/2\) where \(f_d(u)=\max(0,u,-d-u)\). This follows directly from the two signed row and column sums. The function \(f_d\) is 1-Lipschitz, so these improvements differ by at most \(t/2\).

Name the two selected continuations B and C. If their branch improvements are \(g_0(B),g_1(B)\) and \(g_0(C),g_1(C)\), comparing to the fixed pairs AB and AC bounds the gap by both \(g_0(B)-g_0(C)\) and \(g_1(C)-g_1(B)\). Averaging, then using the within-continuation bound, gives \(G\le(t_B+t_C)/4\le(1-2\epsilon)/2\).

If equality holds with positive gap, both continuations have maximum discrimination \(b=1-2\epsilon\), forcing the identical oriented channel \((\epsilon,1-\epsilon)\). On each branch the corresponding independent-star scores therefore agree. Each perturbed branch score moves by at most \(\delta/2\) from that same value. Their difference, which must be at least \(b/2\), is at most \(\delta\). This proves the necessary radius.

## Construction at that radius

Take A fair and root independent. Given A and the root, choose B and C independently. On A=0 let their root correlations be respectively \(2b,0\); on A=1 reverse them. These are symmetric conditional channels and valid since \(b\le1/2\). All single channels obey the floor, with marginal discrimination \(b\) for B and C. Adaptive accuracy is \(1/2+b\). AB and AC score \((1+b)/2\); BC has the same score, since disagreement is a tie by reflected symmetry and agreement has accuracy equivalent to either singleton.

The AB and AC tables move by signed checkerboards of magnitude \(b/4\) conditional on each root, each giving joint TV \(b/2\). For BC, write the bias of either continuation as its mean plus its opposite A-dependent deviation of magnitude \(b/2\). Conditional independence given A makes the unconditional checkerboard amplitude \(b^2/4\) at either root, for TV \(b^2/2\le b/2\). Thus the law is admissible at exactly the necessary radius and attains gap \(b/2\). At larger radii reuse it. This determines the high-floor plateau but not the curve below its onset.

## Rigidity exactly at the onset, and a stability bound along the plateau

Suppose \(b>0\) and a policy attains the plateau. Both continuation contrasts equal \(b\). Write \(k_B,k_C\) for their A=0 signed cells in the notation above. Equality in the Lipschitz inequalities forces the entire segment from \(k_B-b\) to \(k_B\) onto the slope \(+1\) of \(f_d\), and the segment from \(k_C-b\) to \(k_C\) onto slope \(-1\). Thus \(k_B=b+p,\ k_C=-d-q\) with \(p,q\ge0\). Equality against both fixed pairs further forces \(p=q\).

Let \(s=[P(A=1\mid R=0)+P(A=1\mid R=1)]/2\). Both continuation cells have the same matched-star value \(k_0=b(1-s)-d/2\). The standard pair-TV bound gives \(|k_B-k_0|,|k_C-k_0|\le\delta\), hence
\[
b|s-1/2|+\frac d2+p\ \le\ \delta-\frac b2.
\]
In particular at the least radius \(\delta=b/2\), every optimizer has a fair, root-independent starter (\(s=1/2,d=0\)); it also has \(p=0\), so both continuations are completely uninformative on their inactive branches. Its adaptive and fixed accuracies are forced to be \(1/2+b\) and \(1/2+b/2\), even though the unobserved three-way coupling need not be unique. Every optimal policy at a larger radius still pays the displayed linear deficit for an informative or biased starter.

## Equal-strength TV curve: the missing high-TV band

If the discrimination \(d\) is common to the starter and all continuations, the within-continuation bound gives \(G\le d/2\). The two starter branches can each help by at most their smaller root mass, so \(G\le(1-d)/4\), the perfect-accuracy bound. Their minimum never exceeds \(1/6\), with equality only at \(d=1/3\). The [equal-strength TV witness](https://github.com/eliottcassidy2000/math/blob/1474520fd918ea514bfe156d7df1a8308fd8d921/research/gauss-broadcast-equal-strength-matched-tv-two-read.md) attains this at \(\delta=2/9\), so the entire remaining band \(\delta\ge2/9\) is a flat \(1/6\). At any point of this plateau the adaptive policy has to be perfect and the starter symmetric: equality of the two-branch minority bound requires equal minority likelihoods and zero final error on both branches.
