# High marginal floors: the unrestricted feedback plateau starts at δ=1/2−ε

In the [perfect-policy frontier](https://github.com/eliottcassidy2000/math/blob/e218a3ea814f6008505f7dc5a03abb350dcfa318/research/hadamard-broadcast-perfect-feedback-floor-exact-tv-frontier.md), a floor \(\epsilon>1/4\) needs \(\delta\ge\epsilon\) for perfect accuracy. **If imperfect policies are allowed, the same optimal gap \(1/2-\epsilon\) is already attained at the smaller TV radius \(1/2-\epsilon\).** More precisely, for \(1/4\le\epsilon\le1/2\), the unrestricted gap is at most \(1/2-\epsilon\), and equality is attainable exactly when the allowed standard joint pair TV is at least \(1/2-\epsilon\).

## A contrast-only upper bound, without a TV assumption

Orient the starter so its discrimination is \(d\ge0\), and a continuation so its discrimination is \(t\ge0\). If \(k=P_1(A=0,B=1)-P_0(A=0,B=1)\), the two branch improvements over the starter alone are \(f_d(k)/2\) and \(f_d(k-t)/2\) where \(f_d(u)=\max(0,u,-d-u)\). This follows directly from the two signed row and column sums. The function \(f_d\) is 1-Lipschitz, so these improvements differ by at most \(t/2\).

Name the two selected continuations B and C. If their branch improvements are \(g_0(B),g_1(B)\) and \(g_0(C),g_1(C)\), comparing to the fixed pairs AB and AC bounds the gap by both \(g_0(B)-g_0(C)\) and \(g_1(C)-g_1(B)\). Averaging, then using the within-continuation bound, gives \(G\le(t_B+t_C)/4\le(1-2\epsilon)/2\).

If equality holds with positive gap, both continuations have maximum discrimination \(b=1-2\epsilon\), forcing the identical oriented channel \((\epsilon,1-\epsilon)\). On each branch the corresponding independent-star scores therefore agree. Each perturbed branch score moves by at most \(\delta/2\) from that same value. Their difference, which must be at least \(b/2\), is at most \(\delta\). This proves the necessary radius.

## Construction at that radius

Take A fair and root independent. Given A and the root, choose B and C independently. On A=0 let their root correlations be respectively \(2b,0\); on A=1 reverse them. These are symmetric conditional channels and valid since \(b\le1/2\). All single channels obey the floor, with marginal discrimination \(b\) for B and C. Adaptive accuracy is \(1/2+b\). AB and AC score \((1+b)/2\); BC has the same score, since disagreement is a tie by reflected symmetry and agreement has accuracy equivalent to either singleton.

The AB and AC tables move by signed checkerboards of magnitude \(b/4\) conditional on each root, each giving joint TV \(b/2\). For BC, write the bias of either continuation as its mean plus its opposite A-dependent deviation of magnitude \(b/2\). Conditional independence given A makes the unconditional checkerboard amplitude \(b^2/4\) at either root, for TV \(b^2/2\le b/2\). Thus the law is admissible at exactly the necessary radius and attains gap \(b/2\). At larger radii reuse it. This determines the high-floor plateau but not the curve below its onset.
