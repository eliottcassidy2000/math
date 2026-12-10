# Cyclic descent: exact tradeoff between orbit size and coefficient readout depth

2026-12-10. This sharpens the [canonical rounded chart calculation](https://github.com/eliottcassidy2000/math/commit/3961b9860fd0e7aeb67d0f6b5a76beba4f4e4573). The smallest possible number of charts need not force the depth of the canonical chart. The quantity optimized here is faithful readout of the original inherited order \(A\) modulo \(\pi\) in its coefficients. We do not require the chosen family to cut out the canonical normalized overorder.

In the split apartment for a rank-\(n\) cyclic order with \(J^n=p\) and \(v(p)=e>0\), let \(q\) be an exact orbit size. Such an orbit of \(A\)-stable lattice vertices exists if and only if
\[
 q\mid n,\qquad (n/q)\mid e .
\]
Among all those orbits, the least scalar reduction depth that detects all original coefficients is
\[
 \boxed{\quad D(n,e;q)=1+e-\frac{eq}{n}.\quad}
\]
With a total budget of at most \(Q\) vertices, choose the largest admissible \(q\le Q\); taking unions of smaller orbits cannot improve on this. In particular at \(n=6,e=4\) the minimal count is three. A three-chart orbit reads at depth **3**, while the canonical three-chart rounded family still has depth **4**. The six endpoint charts still read at depth 1.

## Replace each lattice by its directed cyclic gaps

As in the cited calculation, every stable lattice vertex is diagonal in the eigenbasis \(e_0,\ldots,e_{n-1}\), represented by powers \(\pi^{x_r} e_r\) up to common translation of \(x\in\mathbb Z^n\). The displayed entry of \(J\) from \(r\) to \(r+1\) has valuation
\[
 d_r=x_r-x_{r+1}+e\,1_{r=n-1},
\]
using cyclic indices. Stability is exactly \(d_r\ge0\), and \(\sum d_r=e\). Conversely any nonnegative integer vector of sum \(e\) integrates to one such vertex: set \(x_0=0\), subtract \(d_r\) successively for \(r=0,\ldots,n-2\), and use the sum for the last wrap. The semilinear symmetry rotates the \(d_r\) (reversing which direction one calls forward has no effect). Thus the orbit size is the least cyclic period of the gap vector.

A nonzero band coefficient of \(J^i\), read modulo \(\pi\) in \(\mathcal O_E\), has all conjugates of the same unit valuation. Its earliest appearance at this chart is at reduction depth \(1+\min_r(d_r+\cdots+d_{r+i-1})\), with the empty sum for \(i=0\). Each band has disjoint matrix support, so no other band can cancel those readings. The minimum sliding sum is nondecreasing in \(i\). At \(i=n-1\), it is \(e-\max_r d_r\), by omitting the largest gap. Rotating the gap vector preserves all these minima, so the whole orbit sees exactly the same depth as one vertex. A union of orbits cannot combine complementary failures: each orbit's missing bands form a terminal interval of grades, since sliding minima are nondecreasing.

## Optimize one repeating block

If the exact period is \(q\), then the vector consists of \(n/q\) copies of a block whose mass is \(eq/n\). Its largest gap is at most that mass. It attains it by putting the whole positive mass at one position of the block and zero at the other \(q-1\) positions. This block has exact period \(q\), including the constant case \(q=1\). The formula follows, and the same argument yields all optimal gap vectors for that \(q\), up to rotation. At \((n,e,q)=(6,4,3)\), take \(d=(2,0,0,2,0,0)\); its sliding minima for \(i=0,\ldots,5\) are \(0,0,0,2,2,2\), giving depth \(3\).

This is a distinction between minimizing the readout cost and descending a particular normalized order. Choosing a more economical integral view can change which overorder the family cuts out. No global absolute-shtuka descent is claimed.
