# Mixed widths at the first Hermite boundary, with an exact final tie

The [below-half staircase](euler_complete_layer_parity_below_half_hermite_staircase_20261212.md) left the critical deficit \(\sqrt n-1\) unresolved. The [sparse layer transfer](kaczynski_sparse_layer_exact_balance_and_rounded_hermite_20261212.md) suggests retaining the signed correction. At the first Hermite boundary the pair term has the same order as the one-width bias. It selects a *mixture* rather than rounding every layer independently.

Fix \(r=b+1\ge2\) layers and odd integer \(c\). Let \(s\) grow through positive integers, \(n=s^2+c\), and \(n-2k=s-1\), restricting to \(k\equiv r\pmod2\). The eventual optimum unordered widths are \(t\) copies of 2, \(b-t\) copies of 3, and one reservoir of size \(n-3b+t\). If \(c\ne2b-1\), the unique optimal \(t\) is \(\min(b,\max(0,(c+1)/2))\). If \(c=2b-1\), both \(t=b-1\) and \(t=b\) are exactly tied and these are the only eventual optima.

## First critical layer

Use the staircase's normalized success statistic
\[
F=\sum_{S\subseteq [b]}(-1)^{|S|}R_{w(S)},\qquad
R_j=[z^j](1-z)^k(1+z)^{n-k}/\binom nj,
\]
with a largest layer omitted as reservoir. The uniform character estimate excludes width 1 (cost of order \(s^{-1}\)); with no 1's the leading gain \(2s^{-3}\) comes only from each width 2 or 3. All larger widths are inferior, as the mixed terms are \(O(s^{-4})\). The same uniform estimate lets us ignore unions of total width at least 6 at the precision below: for totals greater than \(n/2\), their complement includes the reservoir and has at least \(n/r\) ports.

The exact three-term recurrence for \(j!\binom nj R_j\) is \(P_{j+1}=D P_j-j(n-j+1)P_{j-1}\), where \(D=n-2k\), \(P_0=1,P_1=D\). Expansion gives
\[
\begin{array}{c|rrr}
 &s^{-3}&s^{-4}&s^{-5}\\ \hline
R_2&-2&1-c&4c-2\\
R_3&-2&0&3c-1\\
R_4&0&-2&8\\
R_5&0&0&6
\end{array}
\]
and errors \(O(s^{-6})\). Thus \(F(t+1)-F(t)\) has successive coefficients \(c-1-2t\) and \(6b-4t-5-c\). A zero in the first occurs at \(c=2t+1\), and the second then equals \(6(b-t-1)\). This selects the upper count of pairs except at the last transition. Fixed \(b\) allows the strict signs to hold simultaneously for all \(t\).

For the last transition remove the \(b-1\) common pairs. In the all-odd count they contribute \((2z)^{b-1}\). The remaining choice is widths \((2,L)\) versus \((3,L-1)\), \(L=n-2b\). Write \(j=k-b\) and \(M=L-1\). The exact count difference, divided by \(2^{b-1}\), is
\[
-\binom Mj+2\binom M{j-1}-\binom M{j-2}
=-\binom{M+2}j\frac{(M+2-2j)^2-(M+2)}{(M+2)(M+1)}.
\]
Indeed the difference is minus the coefficient of \(z^j\) in \((1-z)^2(1+z)^M\). At \(c=2b-1\), \(M+2=n-2b+1=s^2\), and \(M+2-2j=D+1=s\). So no further asymptotic term can lift this tie. Away from the exact tie, the same two width lists differ by a signed square defect, irrespective of whether either one is globally optimal.

## Higher Hermite boundaries: next centering term

Fix \(a\ge3\); let \(x>0\) be the largest root of \(H_a\), and assume \(D=x\sqrt n-1+u/\sqrt n+o(n^{-1/2})\). Then the preferred width is \(a\) for \(u<-x(x^2+2a+1)/12\), and \(a+1\) above that threshold; sufficiently large optima are unique away from equality. The exclusion of all other widths follows from the same uniform estimates and the order \(n^{-(a+1)/2}\) common gain. Pair terms are \(O(n^{-a})=o(n^{-(a+2)/2})\).

For fixed \(j\) and \(X=D/\sqrt n\), the generating factor, on the scaled variable \(v\), has logarithm \(Xv-v^2/2+(Xv^3/3-v^4/4)/n+O(n^{-2})\) on bounded disks. After division by \(\binom nj\) the first correction to \(n^{j/2}R_j\) is
\[
G_j(X)=\binom j2 H_j(X)+XH_j'''(X)/3-H_j''''(X)/4.
\]
Here \(H_{a+1}(x)=-H_a'(x)\), \(H'_{a+1}(x)=0\); the differential equation yields \(H_a''/H_a'=x\), \(H_a'''/H_a'=x^2+1-a\), and \(H_a''''/H_a'=x(x^2+3-2a)\) at \(x\). Consequently the coefficient of \(n^{-(a+2)/2}\) in \(R_a-R_{a+1}\) is \(H'_a(x)[u+x(x^2+2a+1)/12]\). This is positive precisely when increasing the width improves the success statistic.

The first boundary is exceptional because the quadratic interaction is of the same order as the next single-layer term. The exact square tie is for this finite marked layer model; it does not give a general arithmetic gluing theorem.
