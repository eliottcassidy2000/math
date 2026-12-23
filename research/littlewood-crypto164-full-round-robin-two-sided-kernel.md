# Full two-sided round-robin bank forgets precisely switching, converse, and circular distances

Ordered session 205/223 · directory 000164-branching-program-time-space (manifest-only scope). Independent continuation of 163, with a new structural classification.

For every pairing chart, two-sided tournament differences are read through disjoint pair sums X_{ij}+X_{il}+X_{kj}+X_{kl}. A difference invisible to ALL perfect matchings on n≥4 even vertices must have every such four-cycle sum zero. Normalize by switching a cut so X_{∞x}=0 for a chosen vertex ∞. Then using pairs {∞,i},{j,k} forces X_{ij}=X_{ik} for distinct finite i,j,k, so all finite edges have a single common bit. Conversely those normalized constant edges vanish on every disjoint pair sum. Thus the universal kernel has dimension n: n−1 switching bits and one converse bit (normalized global complement). This is the exact switching/converse quotient retained by all two-sided pairing charts.

For the round-robin family on n=2k, m=2k−1, a larger but equally explicit kernel appears. Normalize X_{∞x}=0. The read involving pair {∞,a} and {a−d,a+d} gives X_{a,a−d}=X_{a,a+d}. Consequently midpoint functions F_d(c)=X_{c−d,c+d} (d≠0, identified with −d) are invariant under translation by 2d. For d a unit, F_d is constant.

We claim every F_d is constant, even d a nonunit. For any d≠0,±1, take the two pairs {a−(1+d),a+(1+d)} and {a−(1−d),a+(1−d)}. They are valid distinct noncentral pairs because m is odd, d≠0,±1. Their four-cycle read equals
F_d(a+1)+F_d(a−1)+F_1(a+d)+F_1(a−d).
F_1 is constant, so F_d(a+1)=F_d(a−1) for every a. Shift by two generates Z_m, proving constancy. The d=±1 case was already settled. Conversely all circular-distance functions F_d constant give zero in every round-robin read, including those involving ∞.

Hence the full round-robin kernel consists exactly of switching plus arbitrary symmetric circular-distance functions on the finite shore. In the normalized gauge it has k−1 independent distance bits; before normalization, n−1+k−1=3k−2 bits. The full bank rank is binom(2k,2)−(3k−2)=2(k−1)². Its difference from the universal all-pairing kernel is precisely k−2 extra circular-distance modes. For k=8 the full round-robin bank leaves 22 bits, while all pairing charts leave 16; for k=32 it leaves 94 vs64.

Exact F₂ rank enumeration at k=2,4,8,16,32 verifies the formula; at k≥4 the first four consecutive round-robin charts already attain the full rank in these cases (finite observation, not proven all k here). This directly connects the prior tournament switching/converse spectrum, cyclic distance and Moore odd cycles, and binary matrix double-sided versus one-sided observations. No global result on tournament isomorphism or any open conjecture is claimed.