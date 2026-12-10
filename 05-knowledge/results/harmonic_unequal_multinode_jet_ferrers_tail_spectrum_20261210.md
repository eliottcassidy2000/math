# Unequal multinode jets: the exact missing Ferrers tails

[Shannon's equidistant equal-jet theorem](https://github.com/eliottcassidy2000/math/commit/84fa00c227f4823b573ba16ca82157205ad84352) omits multiples of the number of nodes. For unequal jet lengths, the holes are the *tail areas* of their Ferrers diagram. This determines the full local Smith spectrum and lets one recover the unknown length profile and the gap valuation from it.

Let \(x_1,\dots,x_s\) in a DVR have pairwise difference valuation \(w>0\), let their positive jet lengths be \(r_1,\dots,r_s\), and put
\[
N=\sum_i r_i,\quad R=\max_i r_i,\quad T_j=\sum_i(r_i-j)_+.
\]
Assume residue characteristic zero or \(p>N-1\). For Hasse evaluation of polynomials of degree \(<N\), the Smith valuations are **\(R\) zeros and**
\[
\boxed{\quad w\,m,\qquad 1\le m<N,\qquad m\notin\{T_1,\ldots,T_{R-1}\}.\quad}
\]
In particular the positive blocks are precisely \(w(T_{j+1}+1),\ldots,w(T_j-1)\), for \(j=R-1,\ldots,0\), with empty blocks omitted. For lengths \(4,2,1\), the three positive readings are \(3w,5w,6w\); the holes are \(1,2,4\). The formula includes the single-node case, and each two-node unequal ladder is a special case.

## Determinantal bound

Translate one node to zero and write \(x_i=\pi^w a_i\); the \(a_i\) are distinct modulo \(\pi\). In a nonzero \(k\)-minor, some determinant term pairs chosen derivative orders \(j\) to degree columns \(\ell\ge j\). Every term has the same valuation lower bound \(w(\sum\ell-\sum j)\). The number of available rows of orders at least \(j\) is \(T_j\).

The minimum matching weight can be achieved on the first \(k\) columns. Move a column \(\ell\) down to an absent \(\ell-1\). If its assigned order is smaller than \(\ell\), no further change is needed. Otherwise replace its order by \(\ell-1\) if that order is not full, which preserves weight. If it is full, swap the orders with one row assigned order \(\ell-1\): the latter's column is necessarily greater than \(\ell\), so the new assignment is legal and lowers the weight. Every order below \(R\) is available at least once. Iterating proves the claim.

For \(k\ge R\), using the first \(k\) degrees, the number of orders at least \(j\) is therefore at most \(\min(k-j,T_j)\). All these maxima are attained among abstract pairings by taking one of every order from \(0\) to \(R-1\) and then filling the remaining copies from highest orders down. One direct check uses \(k-j\) and \(T_j\): \(j+T_j\) is nonincreasing in \(j\), with consecutive decrement \(\#\{i:r_i>j\}-1\). The filling threshold is where these two bounds cross. Consequently the \(k\)-th determinantal valuation is at least
\[
w\left(\binom{k}{2}-\sum_{j=1}^{R-1}\min(k-j,T_j)\right).
\]
For \(k\le R\) a unit minor is available at the maximal node.

## An independent row set for every minimum, without genericity

Fix a distinguished node of length \(R\). For \(k>R\), choose the unique nonempty block threshold \(j\) and \(1\le l\le \#\{i:r_i>j\}-1\) with \(k=j+T_{j+1}+1+l\). Take all available rows of orders \(>j\), and orders \(0,\ldots,j\) at the distinguished node. The remaining \(l\) rows are chosen among nodes other than the distinguished one having order \(j\). This is precisely the order multiset that gives the abstract lower bound.

Over the residue field let \(P\) be a polynomial of degree \(<k\) killed by the already retained rows, and \(Q=P^{(j)}\). All ordinary integrations and conversions to Hasse derivatives used below are valid in the stated characteristic range. The lower derivatives at the distinguished node fix the integration constants. The remaining conditions are
\[
Q(a_*)=0,\qquad
Q'=\left(\prod_i (X-a_i)^{(r_i-j-1)_+}\right)B(X),
\qquad\deg B\le l-1.
\]
This is an \(l\)-dimensional space. Evaluations of \(Q\) at all eligible additional nodes are jointly injective. If they all vanished, the polynomial would have total vanishing multiplicity at least \(T_j\), whereas its degree is at most \(T_{j+1}+l<T_j\). Therefore some \(l\) of those evaluations are independent. Their rows give a minor attaining the lower bound. Differences of successive determinantal valuations give the blocks in the statement.

## Inverse readout and compatible Frobenius packets

With at least two nodes, the largest valuation is \((N-1)w\), because \(T_1=N-s\le N-2\). Thus \(w\) is recovered from the spectrum itself. The zeros give \(R\), the holes give the descending tail list \(T_j\), and
\[
T_j-T_{j+1}=\#\{i:r_i>j\}
\]
recovers the whole unordered multiplicity partition, including the number of nodes. No locations are recovered, and none were needed.

In equal characteristic \(p\), suppose all lengths are multiples of \(q=p^a\) and \(N/q\le p\). By the [exact Frobenius block decomposition](https://github.com/eliottcassidy2000/math/commit/83a25f86cf222066c52ec34bb636919a04eef130), first divide the lengths by \(q\), then use this formula at gap \(qw\), then repeat every entry \(q\) times. Here again the positive Smith entries diagnose the packet: their common multiplicity is precisely \(q\), because they are strictly distinct in the divided problem. This overlap between the two techniques describes a class of small-characteristic clusters without pretending the large-characteristic proof applies to arbitrary such clusters.
