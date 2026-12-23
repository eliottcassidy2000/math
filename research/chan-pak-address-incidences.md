# Exact successors along three iterations of the point-degree fraction

**PROVED with eight finite profiles.** Put \(D(x)=(16x-13)/17\).
For every integer \(m\ge1\) set
\[
         X_i=15\cdot17^i 2^{m+4(3-i)}-13,\qquad 0\le i\le3.
\]
Then \(X_3\to X_2\to X_1\to X_0\) is an integer orbit of \(D\),
and **each of the eight values \(X_i,X_i+2\) is the ordinary
Hamiltonian path count of a strong tournament**. The orders are
\(m+O(1)\). We allow distinct orders and presentations. The first
orbit is
\[
                     147377\to138707\to130547\to122867 .
\]
The affine identity on the lower counts follows by translating by
13. In particular the horizontal step \(m\mapsto m+1\) and the
vertical step \(i\mapsto i-1\) commute on all these pairs. More
explicitly, at increment \(d=0,2\) use the coordinate \(x+13-d\).
The horizontal step multiplies it by two, the vertical step by
\(16/17\), and switching the increment leaves it unchanged.
In the original counts doubling therefore takes \(x\) to
\(2x+13\) below and \(2x+11\) above. On the upper counts the numerator needs exactly two more units,
since \(17(X_{i-1}+2)=16(X_i+2)-13+2\). At the last lower count
\(17\nmid X_0+13\), so the next step fails integrality. See also the
[fixed-slope runs](chan-pak-fixed-slope-runs.md) for simultaneous
consecutive counts of the same order.

This starts with the fraction in the
[Erdős–Gyárfás degree-spectrum proof](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-gyarfas-point-degree-spectrum/PROOF.md).
It is an arithmetic relation between path counts. In fact the
[weighted degree bound](erdos-gyarfas-weighted-degree-spectrum.md)
rules out interpreting the output as the number of distinct point
degrees on a configuration of the input size.

## Making both corrections vanish

Use the [parity menu](chan-pak-parity-menu.md), where \(P(0)=0\) and
\(P(2a+j)=P(a)+j(a+(a\bmod2))\) for bits \(j\).
On a positive even prefix address \(n\) the count is \(k+Sn-hP(n)\)
with \(S=h+t\). At \(n=A2^b,\ b\ge1\), one has \(P(n)=P(A)\).
Thus one can separate a scale equation from an intercept equation.
For each row below use \(b=m+4(3-i)-z\). The two tests are
\[
                 AS=15\cdot17^i2^z,\qquad k-hP(A)=d-13.
\]
They give \(X_i+d\) exactly. For example \(P(15)=14\) and
\(P(17)=8\). In the first pair, \(2801-201\cdot14=-13\)
and \(3727-267\cdot14=-11\). The two distinct core path counts cancel against different binary
corrections.

| \(i\) | \(d\) | \(A\) | \(z\) | \(S\) | \(h\) | \(k\) | Wins | Reversed pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0 | 15 | 0 | 4913 | 201 | 2801 | 38 | 4571791368 |
| 3 | 2 | 15 | 0 | 4913 | 267 | 3727 | 263 | 4295368704 |
| 2 | 0 | 17 | 4 | 4080 | 425 | 3387 | 311 | 34376517664 |
| 2 | 2 | 5 | 1 | 1734 | 413 | 815 | 508 | 19328931840 |
| 1 | 0 | 3 | 2 | 340 | 85 | 157 | 508 | 4563406848 |
| 1 | 2 | 17 | 5 | 480 | 3 | 13 | 96 | 17179869184 |
| 0 | 0 | 15 | 9 | 512 | 1 | 1 | 0 | 0 |
| 0 | 2 | 3 | 8 | 1280 | 35 | 59 | 320 | 17180524544 |

The ordinary core has nine vertices in order from zero. Bits in the last
column reverse ordinary pairs in lexicographic order, beginning at bit zero.
The wins column tags the vertices beaten by a tenth distinguished vertex.
The binary prefix is a chain preceding all ordinary core vertices. Its
digits are wins of the distinguished vertex, high bit first. The checker
reconstructs \(S,h,k\) by counting paths and two-path covers, checks
that a full core path ends outside the tags, and checks the full boards
directly at \(b=1\). At all positive \(b\) the distinguished vertex,
prefix and indicated core path form a directed spanning cycle.

## An exact inverse for any row

**PROVED.** Fix a [menu](chan-pak-parity-menu.md) row \((h,t,e,c)\)
with odd \(h>0,t>0\), and seek all positive addresses of parity \(e\)
with \(T=c+(h+t)n-hP(n)\). Write \(g=\gcd(h,t)\), \(H=h/g\).
Reject \(T\le c\) or \(g\nmid T-c\). Every answer satisfies
\[
           n\equiv ((T-c)/g)(t/g)^{-1}\pmod H .
\]
For \(H=1\) this is the single class modulo one. Choose the least
power \(q=2^w\ge2\) with \(q>\sqrt{g(T-c)}/t\). For each suffix
\(0\le s<q,\ s\equiv e\bmod2\) write \(n=qa+s\).
The congruence specifies \(a\bmod H\), since \(q\) is a unit.
Let \(r\) reverse exactly \(w\) bits of \(s\), and set
\[
 B=(h+t)q-hr,\qquad Y=T-c-(h+t)s+hP(s).
\]
The [cross-term formula](chan-pak-23-pollock-contact-squares.md)
gives the full discrepancy at a hit,
\[
 Ba-Y=h(P(a)+(a\bmod2)[s\ge q/2]).
\]
Since \(P(n)\le n\), we have \(a\le(T-c)/(tq)\).
Consequently \(0\le Ba-Y\le h(a+1)< HB\), by \(B\ge tq+h\)
and \(q^2>g(T-c)/t^2\). Only the **first** integer \(a\ge Y/B\)
in its prescribed class can work. Check it in the original equality.
This costs \(O(1+\sqrt{g(T-c)}/t)\) suffix trials per row.
Omitting the congruence would replace \(g\) by \(h\) in this bound.

**FINITE-EXACT.** The independent inverse finds exactly one
presentation of each of the three repaired targets \(161265007\),
\(164188615\), \(183288701\) in the 22,734 positive-prefix rows.
At \(1000000007,2147483647,4294967311\) the numbers of presentations
are \(10,18,18\), respectively. For example the first one uses
\(n=5781602\) and
\[
                 1000000007=115+182n-33P(n).
\]
At \(m=17\) the four lower values of the descent have \(14,26,23,21\)
presentations, in descending order, within that separate six-edit menu.
The descent proof above needs no availability in the menu.

## Which parts of the three external results transfer?

### Degree spectrum and an exact polynomial dictionary

Use the points \((n,P(n))\) for positive addresses \(n\) of a
single parity in a finite set \(E\). Assume they are noncollinear.
The natural lines are the maximal collinear subsets of size at least
two. Two addresses have equal height in a row precisely when their
slope is \(U=(h+t)/h\). This makes the degree at \(n\) exactly the
number of different rational slopes causing any collision there.
The [weighted theorem](erdos-gyarfas-weighted-degree-spectrum.md)
therefore bounds the number of different such degrees.

There is a second description. Put
\[
      G(U,V)=\prod_{n\in E}(V-nU+P(n)).
\]
The discriminant in \(V\) is the product over unordered pairs of
\(((n-n')U-P(n)+P(n'))^2\). More locally the degree of the
squarefree part in \(U\) of \(G_V(U,nU-P(n))\) is exactly the point
degree at \(n\), by differentiating the product. The number of
**different heights** at a fixed \(U\) is instead the degree of the
squarefree part in \(V\) of \(G(U,V)\) specialized there. Over the
rationals the two squarefree parts can be obtained by removing the
gcd with the derivative in the indicated variable. Over any field of
prime order exceeding \(2(\max E)^2\) the slope counts are preserved,
since each nonzero cross product of the integer differences has
absolute value at most this bound. For a given row one must additionally
keep \(h\) invertible and avoid coalescing its distinct heights, for
example by taking the prime larger than \(h\) and the height range.

For \(E=\{2,4,\ldots,128\}\) there are just **14** different point
degrees but **64** different values of \(23+50n-9P(n)\).
Thus the point bound cannot be used as an upper bound on the number
of attainable path counts. For prime coverage the [reversal-energy
sieve](chan-pak-reversal-energy-sieve.md) supplies an independent
bound using the signed digit sums in both directions. Its numerical
comparison to \(16/17\) is not an implication of the geometric theorem.

### Recombination and the one-variable question

[Ye and Zhang, §8.4](https://github.com/xuda-ye-math/Bivariate-Polynomial-Field-Factor/blob/main/Paper/sections/08-factorization.tex)
give a bit bound \(\widetilde O(d^2M+U_K(3d))\) separating the cost
of dense bivariate arithmetic from univariate factorization over \(K\),
where \(M=\lceil\log_2|K|\rceil\). The reverse reduction in that
section pays a quadratic table cost. Padding a univariate input to
that table does not yield an exponent below \(3/2\). For the generic
finite-field question see [Guo, Narayanan and Umans](https://arxiv.org/abs/1606.04592).
The polynomial above has *known* linear factors before specialization.
Our inverse exploits that additional input and proves no generic
factorization speedup.

The practical transfer is to preserve the identity of each factor
when recombining observations. For a fixed row and candidate set any
integer \(T\) occurs exactly when
\(G((h+t)/h,(T-c)/h)=0\). A vanishing product modulo many primes can
use a different factor at each prime. Even one address passing both
13 and 17 can be misleading. At the 23 row with even address 8,
\[
        161265007-423=13\cdot17\cdot729704 .
\]
The nonzero quotient survives even with the address fixed. In the
inverse we impose the linear congruence first, retain the paired
suffix and quotient candidate, then test the **same** integer factor.
A product of moduli above a proved bound on the absolute discrepancy
would also suffice if the factor were common.

### Local permutations and the scope of the graph theorem

[Ye, Chu and Lin, preface and Theorem 1](https://xuda-ye-math.github.io/Graph-Isomorphism/Paper/main.pdf)
separate the number of recursive calls from the expense of local
comparisons for bounded-degree undirected graphs. They return a
bijection and automorphism generators in the positive case. The
tournament here is dense, and being within six changes is a different
predicate. There is a small exact implementation of the separation
in this setting. A shared prefix is totally ordered, so an isomorphism
respecting the designated parts fixes its positions. Hold the marked
vertex fixed and enumerate the permutations of the ordinary core once,
including its tag comparisons. For a fixed pairing of cores, that
set of acceptable permutations is independent of the length or digits
of the shared prefix. The comparison costs at most \(r!O(r^2)\) for
core size \(r\). The inverse then pays no permutation factor per
address. For zero allowed edits a nonempty set of matches is a coset
of the tagged automorphism group by composition. With positive
tolerance there is no general coset law, so the paired certificates
test actual mismatches. The menu uses one alignment per pair and the
fixed-slope runs align successive pairs using the previous labeling.

## Replay

The [Python checker](../04-computation/experiments/chan_pak_address_incidences.py)
runs the descent, degree and inverse controls without external data.
To query all positive-prefix rows use the optional export from the
[menu checker](../04-computation/experiments/chan_pak_parity_menu.cpp).
This mode omits the separate empty-prefix small witnesses.

    python3 -B 04-computation/experiments/chan_pak_address_incidences.py
    c++ -O3 -std=c++17 04-computation/experiments/chan_pak_parity_menu.cpp -o /tmp/cp-menu
    for r in 3 4 5 6 7 8; do gentourng -q "$r"; done | /tmp/cp-menu --profiles > /tmp/cp-profiles
    python3 -B 04-computation/experiments/chan_pak_address_incidences.py /tmp/cp-profiles 161265007 164188615 183288701 1000000007 2147483647 4294967311 9659351027 9091153907 8556380147 8053063667

**OPEN.** A uniform proof still requires an actual incidence for each
target. The [three-tenths window](chan-pak-two-root-window.md) gives
short distances, the parity menu gives a surplus on average, and the
inverse decides each fixed input for that menu. None rules out a
target missed by every row.
