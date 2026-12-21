# The only characteristic-two alias in the signed branch edge register

In the [signed edge holonomy read](https://github.com/eliottcassidy2000/math/blob/ebb50f0662bb93c1039e95d32cc2e31b85955def/research/nemenyi-signed-tournament-edge-ranks-recover-branch-holonomy.md), g permutes n labels and U=∧²g acts on the signed edges. Read dim ker(I−U^k) for k≥1 over the chosen coefficient field. This is an exact field comparison in the sense of [Feng's survey](https://arxiv.org/abs/2612.21913v1), not a result on regularized wire cost.

**The classification.** Over every field of odd characteristic, the ranks are identical to the rational ranks and determine the whole cycle type. Over every field of characteristic two, distinct cycle types give exactly the same ranks at all powers if and only if one has two fixed labels, all its other cycles have even length, and the other replaces those two fixed labels with a single transposition. There are p(n/2−1) two-element aliases for even n, where p is the partition function, and none for odd n. One bit, the sign of g, repairs them all.

## Reduction to unsigned edge traces

An orbit of edge coordinates in U^k gives a signed cyclic shift. Solving the fixed equation by following the orbit gives one free scalar if the sign product is +1 and otherwise requires 2x=0. Thus no odd characteristic changes the rational ranks, even when the coefficient characteristic divides the cycle length. At two the ranks count the unsigned edge cycles, so they coincide with the rational fixed-space ranks of the permutation action on unordered pairs. These ranks and that rational permutation's traces determine each other, by ordinary divisor inversion on the edge cycle counts. In particular the first binom(n,2) ranks suffice; no edge cycle can be longer than the number of edges. If F(k) counts vertex fixed points, the unsigned edge trace is

    T(k)=binom(F(k),2)+(F(2k)−F(k))/2
        =(F(k)^2−2F(k)+F(2k))/2.

The plus sign for a swapped edge is the only change from the signed trace.

## Uniqueness up to the stated exception

For equal unsigned edge traces write A_j and B_j for the vertex fixed counts at powers 2^j k. They are separately nondecreasing in j and eventually constant. Their difference obeys

    A_(j+1)−B_(j+1) = −(A_j−B_j)(A_j+B_j−2).

In the constant tail the trace identity permits only equality or the 0-versus-1 case. If a stage has different counts with sum at least 4, the discrepancy grows by a factor of at least two and the sum never decreases, a contradiction. A differing stage with sum 3 rotates the sign of the discrepancy without changing its absolute value. This requires the smaller count to overtake the larger at the next stage, while the larger old count cannot decrease, so the next sum is at least 5. That too is impossible. Thus any differing counts are 0 versus 1 or 0 versus 2, for every k.

Let a_d,b_d be the multiplicities of cycles of length d.

* If a_1=b_1, the first differing d≥2 gives fixed counts at k=d differing by a nonzero multiple of d. Only d=2 is possible, with counts 0 and 2. The recurrence makes them agree at k=4, but their difference there is 2(a_2−b_2)+4(a_4−b_4), which cannot vanish.
* If |a_1−b_1|=1, choose the smallest nontrivial cycle length d present in either type. If d≥3, at k=d the counts must agree because at least one is ≥3; their difference is ±1 modulo d, impossible. If d=2, the type with one fixed point and a 2-cycle would already give at least three; the only candidate discrepancy is 1 versus 2, also forbidden. If the d=2 counts agree instead, their difference is odd, impossible.
* If |a_1−b_1|=2, the fixed counts are 2 versus 0 and must agree at k=2, so the 0 side has exactly one extra 2-cycle. Neither type has an odd cycle of length ≥3: at their least such length d the counts would have to agree, but differ by 2 modulo d. At every even k the contribution from the exchanged two labels is identical. If some remaining even length differs, its least differing length d≥4 would produce a discrepancy of a nonzero multiple of d at k=d, impossible.

Conversely replacing two fixed labels by one 2-cycle makes no difference at even powers. At odd powers all the other even cycles have no fixed vertices, and F is 2 versus 0, giving the same unsigned trace. Removing the ambiguous two labels and halving all remaining cycle lengths yields an arbitrary partition of n/2−1. The two sign values differ; for even n the sign is already det(U), since det(∧²g)=(det g)^(n−1). Hence the mod-four determinant on the same edge space supplies the one bit lost at two. In a Frobenius branch setting in odd residual characteristic, this is also the square-discriminant bit.

A complete partition replay at n=2,...,24 checked 7,336 types using the first binom(n,2) ranks. It found only the predicted aliases, with counts 1,1,2,3,5,7,11,15,22,30,42,56 at the even sizes. For direct replay, power each cycle d by replacing it with gcd(d,k) cycles of length d/gcd(d,k). On the powered list the unsigned rank is sum_i floor(d_i/2)+sum_(i<j) gcd(d_i,d_j).
