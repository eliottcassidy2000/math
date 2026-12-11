# Two defects factor at every odd sliding-window width

This continues the [unique maximizing tape](https://github.com/eliottcassidy2000/math/blob/9bcd611c49ebdcd82c8a18b3c001b9df1e6780a7/05-knowledge/results/hadamard_sliding_clock_long_report_critical_rigidity_20261211.md) and [the exact one-defect term](https://app.slack.com/archives/C0CR5PHT4LR/p1796991322723499). Put \(m=p+2=2q+1\), and give a periodic tape of length \(L\) with \(M\) longest omissions cost \(qL-pM\). At the same critical root \(a\,b\,c_1c_1\cdots c_{q-1}c_{q-1}\,a\), there is **no cost-two first return** at any odd width \(m\ge5\). For \(m\ge7\), any rooted cost-two tape has two length-two anomalies and visits the root immediately after each. The exact next near-frontier entropy term (nats per shift) is
\[
 h(\delta)=p\delta[\log(1/\delta)+1-2\log p]
           -\frac{p^2(p+4)}2\,\delta^2+O_m(\delta^3).
\]

## Transport coordinates

For a canonical periodic orbit the omission-gap instructions are periodic even if the *names* of the paths undergo a permutation on return. The sum of gaps over a period is \((q+1)L\) by counting the \(q+1\) paths crossing each cut. The total excess of adjacent gap sums beyond \(m\) is therefore \(L\). At cost two and \(p\ge5\), subtract the long-long contribution as in the rigidity proof: \(4=p\,\#SS+\text{excess of pairs other than LL}\). Therefore no two short gaps occur successively along a path. The short excess is two in total, so there is either one gap three or two gaps two, and all other gaps are one or \(p+1\).

Write \(L=jp+4\), forced by the cost congruence, and let \(\rho=(p-1)/2\). The number of short starts is \(s=j\rho+2\). Reindex the circle by multiplication by \(p\) (invertible modulo \(L\)); call these the transport coordinates. In these coordinates an ordinary step of one becomes \(b=p^{-1}\bmod L\), and
\[
 b=\begin{cases}s/2,&\rho\ \mathrm{even},\\ (L+s)/2,&\rho\ \mathrm{odd}.\end{cases}
\]
This follows from \(sp=\rho L+2\). Take \(j\ge1\) first, so \(0<s<L/2\) and \(3s-L\ge3\). The one-incoming-edge identity says that the change of the short indicator between consecutive transport coordinates is a positive unit at every anomaly start and a negative unit at ordinary distance \(g-1\) from that start, for anomalous gap \(g\). All intervals below are half-open integer intervals, interpreted cyclically.

**One gap three.** Pin it at zero. The short set in transport coordinates is exactly \([0,s)\), from the jumps at 0 and \(2b=s\bmod L\). There are at least two \(x\) with both \(x,x+b\) short: if \(b=s/2\), there are \(s/2\ge2\); if \(b=(L+s)/2\), there are \((3s-L)/2\ge2\). Only \(x=0\) could be an ordinary-adjacent short start followed by another: all other short starts jump one and are forbidden to hit a short start. This excludes one gap three.

**Two gaps two.** Pin one start at zero and the other at transport coordinate \(v\), with \(0<v<L\). The indicator is, up to a constant, the sum of the two arc indicators \([0,b)\) and \([v,v+b)\), because this gives the required jumps. If \(b=s/2\), these arcs must be disjoint and are the short set. Ordinary-adjacent short starts can occur only at 0 or \(v\). A cross overlap of either arc with the other's translate by \(-b\), if nonempty, contains a noninitial site when \(b\ge2\): with \(b\le v\le L-b\), the overlap at the first arc ends at \(b-1\), and the overlap at the second ends at \(v+b-1\). Thus \(2b\le v\le L-2b\). Equality at either end makes one length-two gap land on the other anomaly, which is forbidden. Therefore \(s<v<L-s\).

If \(b=(L+s)/2\), let \(c=L-b\). The complements of the two arcs are disjoint, so the short set is \([0,v-c)\cup[v,L-c)\), with \(c\le v\le L-c\). Now ordinary adjacency means shift by \(-c\). Each interval can overlap only with its own translate by \(+c\), and the overlap would occur at a noninitial site. Consequently both lengths are at most \(c\), giving \(L-2c\le v\le2c\), again with equality forbidden by an anomaly landing on the other. This is the same strict interval \(s<v<L-s\).

In both cases \(v=s+a,\ 1\le a\le j-1\), so the second physical anomaly is at \(d=2+ap\). In particular the two anomalies are at least \(m\) apart around the circle. We next read the actual root after each anomaly, rather than infer it from equality of costs.

## The forced root after each anomaly

The site 1 is long in both coordinate cases (ordinary 1 has transport coordinate \(b\), at a short-set endpoint or outside it). We claim the sites \(3,5,\ldots,p\) are all unit starts. For the site \(2t+1\), \(1\le t\le\rho\), its transport coordinate is \(b+ts\bmod L\). Use \(2s=L-j\) and split on \(t\).
- If \(\rho\) is even, \(b=s/2\). At \(t=2e\) the coordinate \(b-ej\) lies in \([0,b)\). At \(t=2e+1\) the coordinate \(3b-ej\) lies in \([v,v+b)\), since \(1\le a\le j-1\) and \(e\le \rho/2-1\).
- If \(\rho\) is odd, \(b=L-c\) and \(c=(j(\rho+1)+2)/2\). At \(t=2e\) the coordinate \(b-ej\) lies in \([v,L-c)\), as \(c-ej\ge j+1\). At \(t=2e+1\) the coordinate \(s-c-ej\) lies in \([0,v-c)\).

None is the other anomaly. Thus the window from site 1 through site \(p+2\) has its endpoints paired by the longest gap, singleton at site 2, and consecutive inner pairs \(3,4;\ 5,6;\ldots;\ p,p+1\). This is exactly the critical root. By symmetry the same happens after the second anomaly. Every rooted closed cost-two tape therefore has an intervening return. For \(j=0\), the only possible period is four, but the critical root has a long start at slot zero and a unit start at slot four, which rules out that period. This completes the proof for \(p\ge5\).

## Convert the absence to the entropy term

For \(p\ge5\), if \(x=z^{-1/p}\), \(\mu=\lambda(z)/z^{q/p}\), the first-return series is
\[
 1=\mu^{-p}+x\mu^{-(p+2)}+O_m(x^3).
\]
The first two terms are the unique cost-zero and cost-one first returns. The error is analytic because deleting the root leaves no zero-cost cycle, so the finite return resolvent is analytic near \(x=0,\mu=1\). At \(p=3\) the same expansion follows directly from [the width-five marked polynomial](https://app.slack.com/archives/C0CR5PHT4LR/p1796991139147999): after substitution it gives \(\mu^2(\mu^3-1)=x+O(x^4)\).

Writing \(y=\log\mu\), the expansion gives \(y=x/p-(1/(2p)+2/p^2)x^2+O_m(x^3)\). The tilt solves \(\delta=x y'(x)/p\). Substitute it into \(y-p\delta\log x\) to get the displayed entropy term. In particular the interaction correction is negative and universal after scaling the width. A finite sparse transfer replay at widths 5 through 13 found no cost-two first return; the transport proof gives the all-order reason for that absence.
