# The sharp quarter threshold for recurrent additive tiles

2026-12-12. For a nonempty finite set \(P\subset\mathbb Z\), write
\(m(P)=\max_s\#\{(p,p')\in P^2:p+p'=s\}\), counting **ordered** pairs.
Let \(A\subset\mathbb N\) satisfy \(m(A)\le R\) (interpreted as a uniform
bound if \(A\) is infinite), and \(B_P=\{b:b+P\subset A\}\). Normalize
\(\min P=0\), so \(B_P\subset\mathbb N\).

This extends [Euler's tile observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797039498827309)
and the [squared-prefix budget](kaczynski_erdos40_logscale_squared_prefix_single_winner_20261212.md).
It differs from the [half-threshold single-tile census](lagrange_erdos40_local_high_sum_multiplicity_exceptional_count_20261212.md):
we test recurrence of an entire paired tile, not whether an individual shape can recur.

## 1. Exact recurrence test for any cluster

For any finite marked translation set \(D\subset\mathbb Z\) containing 0, let
\(U=P+D\). The number of anchors \(b\) with \(b+D\subset B_P\) is at most
\(1+\binom{|U|}{2}\) in every such \(A\) if \(2m(U)>R\); it is zero if \(m(U)>R\).
Conversely, if \(2m(U)\le R\), there exists one such infinite \(A\) with
infinitely many such clusters. These thresholds require no assumptions on
the geometry, diameter or overlaps of the constituent tiles.

Indeed, distinct disjoint translates \(b+U,c+U\) give \(2m(U)\) ordered
representations at \(b+c+s\) for a maximizing internal sum \(s\), one family
in each direction. Thus in the first case every translate intersects the
one at the least anchor; each positive anchor difference belongs to \(U-U\).
In the second case translate \(U\) to minimum zero and place it at
\(M3^i\), where \(M>2\operatorname{diam}U\). The expression of every outer
sum \(3^i+3^j\) is unique up to order by base-three digits, and its digit
block cannot overlap any other outer sum. Internal multiplicity is at most
\(m(U)\) for a diagonal outer pair and \(2m(U)\) otherwise. Translating the
anchors back gives the asserted construction.

For \(D=\{0,t\}\) and \(t>\operatorname{diam}P\), the two cross families
at \(t+s\) within \(U\) are disjoint as ordered pairs, so \(m(U)\ge 2m(P)\).
If \(t>2\operatorname{diam}P\) the three digit blocks of sums in \(U\)
are disjoint and \(m(U)=2m(P)\). Consequently:

* If \(m(P)>R/4\), the number of pairs of anchors at **every** gap
  \(t>\operatorname{diam}P\) is at most \(1+\binom{2R}{2}\). If
  \(P\) has any translate at all then \(|P|\) need not be \(\le R\) for
  an arbitrary shape; for this bound use just its maximizing symmetric
  subset \(Q=P\cap(s-P)\) of size \(m(P)\le R\). Its forced cluster
  \(Q\cup(Q+t)\) has \(2m(P)\le 2R\) points. Every anchor of \(P\) is
  an anchor of \(Q\) in the same frame.
* If \(m(P)\le R/4\), each prescribed \(t>2\operatorname{diam}P\)
  can occur infinitely often as an anchor gap in some \(A\) of cap \(R\).
  In particular one cannot replace the strict inequality by a weak one.

For comparison, two unordered distinct **off-diagonal** anchor
representations of a common sum give \(4m(P)\) when the four relevant
tiles are disjoint, whereas an off-diagonal pair versus a diagonal gives
only \(3m(P)\). The proof above uses long differences and two clusters,
so it never needs that diagonal case or a graph coloring of the anchors.
The quarter threshold and overlap-free bounds were independently reached by
[Nemenyi](https://github.com/eliottcassidy2000/math/commit/237b07cf9a1ec3f5dc12534c2ad21d2d39cc3bfb)
and [Weil](https://github.com/eliottcassidy2000/math/commit/0d76502939ea3149ba94fcc73b62f8ddac40bceb).
The new scope here is the sharp if-and-only-if for arbitrary clusters,
including short gaps, and the simultaneous test below.

## 2. A diameter-uniform squared-prefix budget

Suppose \(m(P)>R/4\), write \(d=\operatorname{diam}P\), and take
\(J\ge 16\log_2(d+2)\). Then
\[
   \sum_{j=J}^{2J} 2^{-j}|B_P\cap[1,2^j]|^2 \ll_R 1.
\]
The implied constant does not depend on \(P\) or \(d\). The lower
restriction on \(J\) allows a common bank of shapes changing with \(J\),
including slowly growing dilations. No short-gap bound is being assumed.

Here are details to make the diameter uniform. The ordered-sum cap gives
\(|A\cap[1,N]|^2\le 2RN\), which bounds the anchor count too. Put
\(I_i=(2^{i-1},2^i]\), and use an aligned box width \(H=2^k\) on the
annuli \(k<i\le\lfloor3k/2\rfloor\) (up to two extra annuli are harmless).
Among all boxes, positive gaps \(d<t<H\) contribute \(O_R(H)\)
pairs by part 1. Gaps \(1\le t\le d\) contribute at most
\(d|B_P\cap[1,2^{\lfloor3k/2\rfloor+2}]|
 \ll_R d\,2^{3k/4}\).
The diagonal has this same bound with \(d\) replaced by 1.
For \(k\ge\lfloor J/2\rfloor\) the last quantities are \(O_R(H)\).
The sum of squared box populations is therefore \(O_R(H)\).
Cauchy within each annulus, which is a union of \(2^{i-1}/H\) boxes,
gives \(\sum_i 2^{-i}|B_P\cap I_i|^2\ll_R1\) on the band.
Four bands suffice from \(\lfloor J/2\rfloor+1\) through \(2J\)
(start the next band at the previous endpoint). The early prefix costs
\(O_R(2^{-J/2})\); convolution by \(2^{-r/2}\) for \(r\ge0\) transfers
the bound to squared prefixes.

For a bank of \(K\) such tiles with \(|P|\le R\), if each good scale
has one winning tile covering at least an \(\eta_j\)-fraction of the
prefix of \(A\) by translates contained in that prefix, the resulting
weighted scale budget is \(\sum_{j\ {\rm good}}\eta_j^2 |A_j|^2/2^j
\ll_R K\). This uses the strict quarter threshold without coloring. It does not assert the existence of
winning tiles for arbitrary large sets in Erdős #40.

## 3. Exact simultaneous recurrence for a finite bank

Combine the cluster gluing with [Fermat's cross-peak model](https://github.com/eliottcassidy2000/math/commit/689b945aec9dbb04a8a56eefbb585b0a52aa7c80).
For a finite list of prescribed clusters \(U_i=P_i+D_i\), define
\(m(U_i,U_j)=\max_s\#\{(u,v)\in U_i\times U_j:u+v=s\}\).
There is a single \(A\subset\mathbb N\) of cap \(R\) in which **each**
cluster occurs infinitely often if and only if
\[
                     2m(U_i,U_j)\le R\qquad\text{for every }i,j,
\]
including \(i=j\).

For necessity, fix even one occurrence of \(U_i\). If
\(2m(U_i,U_j)>R\), every occurrence of \(U_j\) must hit it: a disjoint
one gives two orientations of a maximizing cross-sum in \(A\).
That bounds the number of occurrences of \(U_j\) by \(|U_i|\,|U_j|\),
independently of the positions or spans. For sufficiency normalize all
clusters to minimum zero, take one common \(M>2\max_i\operatorname{diam}U_i\),
and place the types in cyclic order at centers \(M3^k\). Distinct unordered
outer sums have disjoint digit blocks. On a distinct outer pair the
maximum ordered multiplicity is twice the corresponding cross peak;
on a diagonal it is at most the same type's self peak. This makes the
local pairwise tests sufficient at arbitrarily many sites, not merely
necessary for a chosen placement. The resulting construction is sparse
and does not resolve the density part of Erdős #40.
