# A tournament test for binary Frobenius seam lifts

Take the [binary quotient incidence graph](https://github.com/eliottcassidy2000/translations/commit/c8d506c5e7a3ac9b5d9da6292d0d9d9f1094bc3f) in a hypothetical mixed optimum of rank 2e+1. Put q=2^e. The q projected small spaces U_i are e-dimensional. Any two intersect in a one-dimensional space with unique nonzero vector v_ij, and the incident v_ij at i exhaust U_i minus zero. These are the data used below; no choices of quotient lines or large rows are assumed possible.

Choose a splitting off the shared line. Each physical lift is the graph of a linear bit b_i:U_i→F₂. The exact constraint is b_i(v_ij)+b_j(v_ij)=1. Conversely this condition alone fills both points above every uncovered quotient point exactly once, without changing any large row. In other words a given quotient is liftable exactly when its complete graph can be oriented so that at each vertex the set of outgoing labels is either empty or is one nonzero linear functional's one-set. This is a tournament realization of the local-to-global gluing test, not just an analogy.

Counting arcs forces exactly one sink: nonzero functionals have q/2 ones, and a tournament on q vertices has q(q−1)/2 edges. Removing the sink leaves a regular odd tournament on q−1 vertices. This is true in *every* splitting. Changing the splitting by an ambient functional flips the same subset of edge bits at both ends, so it preserves the physical-lift constraint and necessarily produces a new member of the same sink-plus-regular class (possibly with a different sink).

## A rank obstruction to additive edge addresses

Suppose there is a simultaneous labeling i∈E=F₂^e and an isomorphism U_i→E at each vertex, carrying v_ij to i+j. This applies to the projected alternating bilinear graph construction U_a={(x,B(a,x)):x∈E} when the kernel of B(c,−) is exactly {0,c} for c≠0. An example is B(a,x)=a x²+a²x over F_q. A physical lift then amounts to assigning a covector l_i∈E* to every i such that (l_i+l_j)(i+j)=1 for all unequal i,j.

Take z_i=(i,l_i)∈E⊕E*, with quadratic form Q(x,l)=l(x) and polar form P. Translate all points by z_0. Then w_i=z_i+z_0 for i≠0 have Q(w_i)=1, and Q(w_i+w_j)=1 for i≠j. Thus the polar Gram matrix of these q−1 vectors has zero diagonal and one off the diagonal. Its binary rank is q−2, since its kernel consists of the constant vectors. But P acts on only 2e coordinates, so q−2≤2e. This fails for every e≥4.

This blocks the most direct additive-address construction at every binary rank above seven, even if the required large projected rows could be supplied. It does not exclude a non-additively coordinated dual hyperoval. The exact graph rule above still tests those, and says where to spend the extra information: on the actual edge labels at both ends, not just on an unmarked K_q.
