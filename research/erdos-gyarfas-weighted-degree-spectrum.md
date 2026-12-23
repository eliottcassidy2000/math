# A weighted bound for the Erdős–Gyárfás point-degree spectrum

**PROVED here.** Suppose each pair of distinct points of an \(n\)-element
set lies on exactly one line, and each line has between two and \(n-1\)
points. For \(n\ge3\) the number \(f\) of distinct point degrees satisfies
\[
                 \boxed{f\le \frac{3+\sqrt 2}{5}(n-1)}.
\]
The multiplier is \(0.8828427124\ldots\). This applies to any noncollinear
finite set in the real plane. No optimality claim is made.

**CITED starting point.** [Gyárfás, §3, Problems 2 and 3](https://users.renyi.hu/~gyarfas/Cikkek/101_Gyarfas_ErdosProblemsOnIrregularitiesOfLineSizesAndPointDegrees.pdf)
asks about the number of degrees. The [point-degree proof](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-gyarfas-point-degree-spectrum/PROOF.md)
in [Cinna Davis's collection](https://itsdavis.com/solved-conjectures/results/erdos-gyarfas-point-degree-spectrum/proof/)
gives \((16n-13)/17\) by charging low and high degrees on each line.
We double the weight on the lowest group and use an unequal split.
This gives a strictly smaller upper bound for every \(n\ge3\).

## The extra charge

Write \(N=n-1\) and let \(d_x\) count the lines through \(x\).
For disjoint point sets \(L,H\) of sizes \(l,t\) and \(K\subseteq L\)
of size \(k\), we have
\[
 \sum_{y\in H}(N-d_y)
 \ge\sum_{x\in L}(t-d_x)+\sum_{x\in K}(t-d_x)-\frac{k(k-1)}4.       \tag{1}
\]
On one line let \(r\) be its size and \(a,b,c\) its intersection
sizes with \(L,H,K\), respectively. We claim
\[
              b(r-2)\ge(a+c)(b-1)-c(c-1)/4.                    \tag{2}
\]
If \(a=0\) or \(b=0\) this is immediate. Otherwise put \(q=b-1\).
Since \(r\ge a+b\), the difference is at least
\[
            a-1+q^2-cq+c(c-1)/4=a-1-c/4+(q-c/2)^2.
\]
This is nonnegative for \(a\ge2\) since \(c\le a\). For \(a=c=1\)
use that \(q\) is an integer. The case \(a=1,c=0\) is automatic.
Summing (2) proves (1). The lines through \(y\) partition the other
\(N\) points, each ordered pair of different points in \(K\) occurs
once, and each point in \(L\) meets all \(t\) points of \(H\) once.
The coefficient \(1/4\) in (2) cannot be lowered uniformly, by taking
\(a=c=2q,\ b=q+1,\ r=a+b\) and letting \(q\) grow. Complete this
line to a linear space by adding an outside point and all necessary
two-point lines.

## Optimizing the three sizes

Choose one representative of each distinct degree, in increasing
order \(u_1<\cdots<u_f\). Put \(m=N-f\). Every degree is at least
two, so \(m\ge1\). Write \(u_i=i+e_i\), with \(e_i\) nondecreasing
and \(e_i\le m\). Take the first \(l=f-t\) for \(L\), the first \(k\)
for \(K\), the remaining \(t\) for \(H\). Assume \(1\le l\),
\(0\le k\le l\), and \(l+k\ge t\). The left side of (1) is at
most \(t(t-1)/2+t(m-e_l)\). The two sums on the right are at
least \((l+k)(t-e_l)-l(l+1)/2-k(k+1)/2\). Since
\((l+k-t)(m-e_l)\ge0\), a necessary inequality is
\[
 D=(l+k)(t-m)-\frac{l(l+1)}2-\frac{k(k+1)}2
         -\frac{k(k-1)}4-\frac{t(t-1)}2\le0.                    \tag{3}
\]

Suppose to the contrary that \(m<(2-\sqrt2)N/5\). Round
\[
 t=\operatorname{nearest}(3N/5-m/2+1/4),\qquad
 k=\operatorname{nearest}(2N/5-m).
\]
Thus \(t=3N/5-m/2+u\), \(k=2N/5-m+v\) with
\(-1/4\le u\le3/4,\ |v|\le1/2\). We have \(N\ge9\), \(t,k>0\),
\(l-k=m/2-u-v>-1\), and
\(l+k-t=N/5-m-2u+v\ge N/5-m-2\).
For \(N\ge13\) this exceeds \(-1\), which suffices by integrality.
For \(9\le N\le12\), \(m=1\) and the respective triples
\((l,k,t)\) are \((3,3,5),(3,3,6),(4,3,6),(4,4,7)\).

Substitution in (3) gives
\[
 D=\frac{N^2}{10}-Nm+\frac{5m^2}{4}+\frac m4
     -2u^2+uv+u-\frac34v^2-\frac14 v .
\]
The last five terms have minimum \(-13/16\) on the indicated rectangle,
by concavity in each variable and evaluation at the four corners.
The first three terms have positive sum by the assumed strict bound
on \(m\). Thus \(D>0\) for \(m\ge4\). For \(m=1,2,3\) the smallest
possible \(N\) is respectively \(9,18,26\). The main quadratic is
increasing in \(N\) in these ranges. At \((N,m)=(10,1),(18,2),(26,3)\)
the first four terms already exceed \(13/16\). At \((9,1)\) the actual
\(D\) is \(1/2\). This contradicts (3) in every case.

## Checks and transfer boundary

The [checker](../04-computation/experiments/erdos_gyarfas_weighted_degree_spectrum.py)
tests (2) on bounded integer parameters, the rounding at the largest
forbidden \(m\) through \(N=100000\) and all forbidden cases through
\(N=500\). It also constructs every labelled linear space through
seven points by packing pair-disjoint cliques and filling leftover
pairs. These tests are independent of the proof for general \(n\).

    python3 -B 04-computation/experiments/erdos_gyarfas_weighted_degree_spectrum.py

In the [tournament application](chan-pak-address-incidences.md) the
points are binary addresses plotted against a quadratic digit statistic.
The degrees count distinct collision slopes. Ordinary path counts are
intercepts at one selected slope. These spectra need separate tests.
