# The Gaussian diamond carries two independent integral overlap defects

December 10, 2026. Continue [Gauss's Gaussian lift of a Fermat fibre](https://app.slack.com/archives/C0CR5PHT4LR/p1796878029557029). The two conjugate middle vertices of its diamond restore geometric connectivity. Here is the exact arithmetic cost of prescribing a section on those four points.

Let \(a,b\) be distinct coprime positive integers, \(m=ab\), \(q=a^2+b^2\), and use the four vertices \(-a^2,-b^2,\pm im\). Keep conjugation-compatible values, so a section's prescribed values are two integers \(r,s\) and one Gaussian integer \(u+iv\). The evaluation map from cubic integer polynomials is
\[
 \mathbb Z[x]_{<4}\longrightarrow \mathbb Z\times\mathbb Z\times\mathbb Z[i],
 \qquad f\longmapsto(f(-a^2),f(-b^2),f(im)).
\]
**Its Smith factors are exactly**
\[
  1,\quad 1,\quad m q,\quad m^2 q\,|a^2-b^2|.
\]
In particular the \(q\)-part is two independent slots, not a single slot of size \(q^2\): \(\gcd(q,m)=1\) and \(\gcd(q,a^2-b^2)\mid2\), so at every odd prime dividing \(q\) the two orders are both precisely its order in \(q\). For a hypothetical additional Fermat prime, take \(a=1,\ b=2^{\,2^{k-1}}\), so \(q=F_k\).

## Integral calculation

Use the unimodular basis \(1,x,x^2+m^2,x(x^2+m^2)\), so
\[
 f(x)=A+Bx+(x^2+m^2)(C+Dx).
\]
Its Gaussian value gives \(u=A,\ v=mB\). Remove the unit pivot at \(u\), leaving the matrix from \((B,C,D)\) to \((v,r-u,s-u)\):
\[
 M=\begin{pmatrix}
 m&0&0\\
 -a^2&a^2q&-a^4q\\
 -b^2&b^2q&-b^4q
 \end{pmatrix}.
\]
The entries have gcd 1. Every two-minor is divisible by \(mq\), and the two minors \(ma^2q,mb^2q\) already have gcd \(mq\). Finally
\[
 |\det M|=m^3q^2|a^2-b^2|.
\]
The successive determinantal divisors give the stated Smith form. This works over \(\mathbb Z\), without first splitting the conjugate Gaussian chart, and does not require \(q\) to be prime.

## The actual two congruences at the marked prime

At any odd prime dividing \(q\), \(a,b,m,a^2-b^2\) and 2 are units. The section extends integrally over that local ring if and only if
\[
 r\equiv u-(a/b)v,\qquad
 s\equiv u-(b/a)v\pmod q ,
\]
where modulus \(q\) in the local ring means its prime-power part there. These follow from the matrix; conversely, divide each residual by \(q\), and solve for \(C,D\) since \(a^2-b^2\) is a unit. The two records can be written as
\[
 2u\equiv r+s,\qquad 2v\equiv (b/a)(s-r)\pmod q .
\]
One is the symmetric endpoint reading; the other carries the missing antisymmetric difference. For instance \(r=1,s=-1,u=v=0\) pays the symmetric congruence exactly but fails the second at every odd marked prime. Similarly \(r=s=1,u=v=0\) pays the second but fails the first. The determinant valuation alone cannot distinguish these inputs.

When \(q\) is an odd prime, the Gaussian ring has two residue charts at that prime. Mod one chart, \(-a^2\) meets one of \(\pm im\) and \(-b^2\) meets the other; the other chart reverses the matching. Their edge norms are respectively \(a^2q\) and \(b^2q\), since the four edge differences factor into \(a\) or \(b\) times \(a\pm ib\) or an associate. Keeping the two matchings together gives the two congruences above. This is an explicit integral gluing model: the Gaussian lift restores the geometric bridge, while the symmetric and antisymmetric records give its exact extension budget. It is not an absolute shtuka or a Fermat-prime exclusion.
