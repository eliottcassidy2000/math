# The two Mersenne pair registers: all invisible four-fault patterns

Fix odd m≥3, N=2^m−1, M=N+2. Edges of the distance clock have layer i when their unsigned distance is ±2^i mod N, with 0≤i<m. A fault is +1 or −1 on a named edge, with the four edges distinct. Use [Littlewood's two registers](./littlewood-mersenne-marked-pair-syndrome-and-three-faults.md): endpoint XOR and layer-weighted total modulo M with weights (−2)^i.

**Exact classification.** Both registers vanish precisely for two families:

1. A parallelogram with successive traversal steps U,V,−U,−V in two distinct layers. Give the opposite edges opposite fault signs within each layer. There are 4N·binom(m,2) such patterns.
2. A binary carry quadrangle: an ordered path of three steps from {2^a,2^a,2^(a+1)} in any of its three orders, closed by the backwards step 2^(a+2); lengths are reduced modulo N. The three exponents are cyclic. There are exactly two allowed sign choices on its four edges, determined up to simultaneous reversal by the odd register. There are 6Nm such patterns.

Thus the total is 2Nm(m+2); the two counts at 31 sites are 1,240 and 930. A geometry that changes four edges does not, by itself, determine the fault signs.

## Proof
Endpoint XOR forces the four distinct edges to form a simple quadrangle. For the odd register absorb the factors (−1)^i into the error signs, so we seek a signed sum of four powers of two congruent to zero mod M. Cyclically shifting exponents is allowed, with sign reversal on a wrap because 2^m≡−1 modulo M.

Without wrapping the sum is either zero or ±M because its absolute value is at most 2^(m+1). If it is zero and terms cancel in pairs, the layer multiset comes in pairs. Otherwise uniqueness of two-term binary sums (including a double) excludes a two-against-two relation, and the only three-against-one relation is 2^a+2^a+2^(a+1)=2^(a+2).

By overall negation take the nonzero case to be +M. Exactly one exponent is zero: an odd number is necessary, and three exponent-zero terms are too small. If the exponent-zero term is positive, the other three sum to 2^m; all are positive and they are 2^(m−2), 2^(m−2), 2^(m−1). If negative, the other three sum to 2^m+2; again all are positive, exactly one is 2, and the others are 2^(m−1), 2^(m−1). Both are cyclic carry relations. After rotating such a relation to multiset {0,0,1,2}, the normalized signed sum lies between −8 and 8, so the sign pattern is unique up to negation (before undoing the wrap and the factors (−1)^i).

For a doubled pair of layers, a quadrangle traversal has signed sum zero as an integer: it is even and has absolute value below 2N. The signs must cancel within layers, and the layers must alternate to avoid an immediate reversal. Four edges in a single layer cannot close a simple quadrangle in its odd N-cycle. Fix the two positive step lengths U,V. A support has a unique vertex where both positive edges leave, so the N translates of the support with vertices 0,U,V,U+V are all distinct. For the carry shape, normalize by multiplying site labels by the inverse of 2^a modulo N. The oriented lengths are 1,1,2,4; the even signed sum must be zero since its absolute value is at most 8. Only the three short edges directed positively against the longest (or the reverse) close. Thus the starting vertex of the positively directed short path and the position of the middle-size edge specify the support uniquely.

Counts were also checked by enumerating the four-cycles through 0 and all sixteen fault-sign choices for m=3,5,7,9; multiply by N/8 to remove the four base-vertex and two direction counts. This classification is for signed pair reports. It does not assert that a fault pattern is a difference of binary progression packings.
