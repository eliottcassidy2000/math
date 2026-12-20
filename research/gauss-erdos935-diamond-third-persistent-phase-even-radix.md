# A four-step test gives the third persistent phase in every even radix

[The second persistent phase](https://github.com/eliottcassidy2000/math/blob/db7cb24f8bfe9b722399a7c5da9d04ebfbd70fa3/research/gauss-erdos935-diamond-second-persistent-phase-even-radix.md) uses a two-step return to the branch immediately below the top branch of the folded radix map. The first longer return gives the next exact persistent value. After excluding eventual entry to both earlier cycles, the maximum liminf disagreement is
\[
 \frac{b(b-1)(b^2-1)}{b^4+1}
\]
for even radix \(b\). In binary this is \(6/17\), attained by the same orbit that gives the \(14/17\) third limsup value in the [binary eight-state calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/7f4c071bce44dd5416d04812d7460684ba623732/abstract-concepts/erdos935-diamond-phase-third-gap.md).

Let \(u=\|\theta\|\) and \(F(u)=\|bu\|\). Write \(w=(b-1)/(2b)\) for the start of the top branch. Put \(G(u)=b^2(w-u)\), and let \(c=(b^4w-b(b-1)/2)/(b^4+1)\), half the displayed disagreement. For every \(c\le u<w\), we have \(F(u)\ge w\), so \(F^2(u)=G(u)\). Indeed
\[
 w-c=\frac{w(1+b^2)}{1+b^4}<\frac1{2b^2},
\]
where the inequality for \(b\ge2\) is equivalent to \((b-1)b(1+b^2)<1+b^4\). Hence \(F(u)=1/2-b(w-u)\ge w\). There are two cases:
* If \(G(u)<w\), the next exit is exactly two steps later.
* If \(G(u)\ge w\), the next exit is four steps later. In fact \(G(u)\le G(c)=w+w(b^2-1)/(1+b^4)<w+1/(2b^2)\), so both \(F^2(u)\) and \(F^3(u)\) lie on the top branch, and
\[
 F^4(u)=b^4(w-u)-b(b-1)/2\ \le\ c
\]
with equality precisely at \(u=c\).

Every orbit with liminf strictly above \(c\) eventually stays above \(c\). If it avoids exits eventually, it lands exactly on the top cycle. Otherwise the second case is forbidden, and successive exit values are iterates of the expanding affine \(G\); boundedness forces its fixed point. That is exactly the earlier period-four signed orbit. At \(u=c\) the second case occurs, the iterates between exit and return stay at least \(w\), and the last formula returns to \(c\). This is a signed eight-cycle, since the first branch preserves the centered sign and the three top-branch steps each reverse it. For \(b=2\) the folded numerators over 17 are \(3,6,5,7,3\).

The argument also classifies orbits staying at or above \(c\) after an actual finite depth: they eventually enter one of the three cycles. No such classification is claimed from equality of liminf alone. The two-step versus four-step check is a first-return constraint, not a statement about the entropy optimum or prime blocks.
