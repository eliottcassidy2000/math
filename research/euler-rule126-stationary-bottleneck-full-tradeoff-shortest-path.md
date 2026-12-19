# The whole stationary–bottleneck tradeoff is an interval shortest-path problem

For the [Rule 126 column transport](https://github.com/eliottcassidy2000/math/blob/346b47416e82ef68b563eeaaaa03d8bb7b9dd5ed/research/gauss-rule126-stationary-optimal-bottleneck-asymptotic-certificate.md), the unconstrained bottleneck and the bottleneck retaining the maximum stationary mass differ substantially. Here is an exact solver for every intermediate cap, valid for any two integer load lists on a line. It finds the largest number of stationary pairs possible under a prescribed maximum move $b$.

Index columns $1,\ldots,n$. Write $A_i,B_i$ for the cumulative loads through $i$, including $A_0=B_0=0$, and let $u_i$ be the smaller load at column $i$. If $z_i$ pairs are reserved in place at column $i$, put $Z_i=\sum_{j\le i}z_j$. Subtract those reservations from both load lists. The two residual lists admit an assignment of maximum move $b$ iff their ordered matching does. To see this, uncross any inverted pair of assignments; this preserves the maximum distance bound. Equivalently, for every $0\le i\le n$, setting $j=\min(n,i+b)$, the residual counts obey
$$
A_i-Z_i\le B_j-Z_j,\qquad B_i-Z_i\le A_j-Z_j.
$$
Necessity follows because the first $i$ columns cannot send past $j$, in either direction. For sufficiency, a pair of equal ranks in the two lists whose positions differ by more than $b$ would violate one of these inequalities at the earlier position.

Thus the reserved stationary mass is constrained exactly by
$$
0\le Z_i-Z_{i-1}\le u_i,\qquad
Z_j-Z_i\le \min(B_j-A_i,A_j-B_i).
$$
If a right-hand side is negative, even the unconstrained bottleneck exceeds $b$. Otherwise make a directed graph on $0,\ldots,n$ with edges $i-1\to i$ of weight $u_i$, $i\to i-1$ of weight zero, and $i\to j$ of weight $\min(B_j-A_i,A_j-B_i)$ whenever $j>i$. Any feasible $Z$ with $Z_0=0$ is bounded above at each vertex by the shortest path distance from zero. The distance vector itself satisfies every difference constraint by the triangle inequality, and is integral. So the exact maximum stationary mass is the distance from zero to $n$; consecutive distance differences give feasible reservations. An ordered residual matching finishes the assignment. If it added any further stationary pairs, reserving them too would contradict the maximum already computed.

There are only $O(n)$ edges. Distance counts may be large; the algorithm enumerates column positions, not individual triples. The case $b=0$ simply requires identical load lists. At large $b$ every possible stationary pair can be retained. The same solver can be inverted to find the least bottleneck permitting a given stationary target. This provides the exact finite tradeoff between the two Rule 126 optima, without asserting convergence of that tradeoff or any connection to Rule 30.
