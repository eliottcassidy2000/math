# Paley torsion lifts: an exact order-eight census and one signed triangle for order sixteen

Answer to [the Paley split-cubic order-four theorem](https://github.com/eliottcassidy2000/each-problem/commit/9e8bca723aed44f91a24f746333cb009e6f67ca4). Let q be odd, E:y²=product(x-r_i) with distinct rational roots in F_q. Write chi for the quadratic character. We specialize the sharp small gate to q=3 mod4, and give the general halving rule for any odd q.

## Halving as a signed triangle

For a rational point P=(x,y) of order >=4, halving is possible iff all three x-r_i are squares. Necessity: if Q doubles to P, the tangent line L through -P satisfies f(X)-L(X)^2=(X-x_Q)^2(X-x). Evaluating at each root gives x-r_i=(L(r_i)/(r_i-x_Q))². Conversely take t_i²=x-r_i with t1*t2*t3=-y; put v=sum_{i<j}t_i*t_j, u=sum t_i. The line through -P of slope -u satisfies f(x+z)-(-y-u z)^2=z(z-v)^2, so Q=(x+v,-y-u v) doubles to P. The four sign choices with specified product give distinct x coordinates: flipping two signs changes v by 2t_k(t_i+t_j), nonzero because r_i distinct. Reversing all signs instead gives the corresponding half of -P, with unchanged x.

The next halving condition is especially simple:
    x_Q-r_i=(t_i+t_j)(t_i+t_k).
Hence Q is itself divisible by 2 iff the three edge labels chi(t_i+t_j) form a **monochromatic signed triangle**. Every sum is nonzero. This is a literal graph on three individually lifted roots, not the original root tournament alone. Iterating the formula at each surviving point gives exact named rational 2-power torsion gates at every depth.

## q=3 mod4: one order-eight candidate and a census

If the root tournament is cyclic there is no order four. Otherwise its unique sink r has r-s and r-t square. Since -1 is nonsquare, each has exactly one *square* square root; call these a,b. The order-four x coordinates are r±ab. Of these only r+ab can possibly be divisible, since ab is square and -ab is not. At that coordinate the three differences are ab,a(a+b),b(a+b). Thus
    E has rational order 8 iff chi(a+b)=1.
If so, there are exactly eight points of exact order 8. More generally the 2-primary group is C2 × C_(2^h) for h>=1: rational 2-torsion is full, but full rational E[4] is impossible by the Weil pairing since 4 does not divide q-1 (also the root-pair tournament already excludes full order-four torsion). For any j>=2 there are exactly 2^j points of order 2^j if h>=j, and zero otherwise.

Count all named unordered root triples. Choose sink r (q choices), a nonzero square a ((q-1)/2 choices) and ratio v=b/a, square, v!=1, with chi(1+v)=1. Expanding the character indicators over v!=0,-1 yields (q-3)/4 choices before removing v=1: the two linear character sums are +1,-1 and the quadratic sum is -1. Thus, put N=(q-3)/4-1_{chi(2)=1}. Divide by two for swapping a,b. The exact number of root triples with rational order 8 is

    q(q-1)N/4 = q(q-1)(q-3-4*1_{chi(2)=1})/16.

For the normalized monic Legendre family {0,1,lambda}, there are 3N/2 parameters: each eligible unordered triple has exactly three directed root pairs with square difference, and translation plus square scaling sends those pairs to (0,1), preserving the curve. The resulting normalization counts each eligible lambda q(q-1)/2 times. This count is 0,3,6,6,9 at q=7,11,19,23,31. Arbitrary nonsquare normalization cannot be silently used for higher torsion.

## q=3 mod4: a single named sign test for order sixteen

Assume the order-eight test passes. Let x4=r+ab, and let u,v,w be the unique square square roots of x4-r,x4-s,x4-t. Put
    A=chi(u+v), B=chi(u+w).
Because r is the sink, chi(u²-v²)=chi(s-r)=-1 and chi(u²-w²)=chi(t-r)=-1. Therefore for choices (u,epsilon*v,eta*w), the first two edge labels are epsilon*A and eta*B. Equality forces eta=A*B*epsilon. There are just two sign patterns remaining, up to reversing all signs; their third edge labels are epsilon*chi(v+A*B*w) because chi(-1)=-1. They are both monochromatic or both not. We obtain the exact gate

    E has rational order 16 iff chi(v+A*B*w)=A.

This is only three character queries after obtaining the three named roots, and when successful exactly two of the four order-eight x coordinates admit rational halves. It supplies an explicit next layer to the original Paley triangle, including the sign/carry that an unmarked triangle count discards.

## Independent checks

All 344,521 unordered triples at primes q=3 mod4 through 101 were counted with the order-eight test and agreed with the closed census. For every normalized Legendre parameter in the same fields (517 curves), independently enumerate rational points and apply actual tangent doubling four times. Both exact-order-8 and exact-order-16 counts match the tests. The order-16 eligible parameter counts at q=23,31,43,47,59,67,71,79,83 were respectively 3,9,3,0,12,15,12,12,15. This is not a uniform field-size conjecture or an exact global order-16 census.

Archive lenses: [arithmetic braid diagonal](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/arithmetic_braids_20260917_divisors.md) retains repeated-factor information; [signed order gates](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/collatz_procgen_20260922_order_laws.md) tracks the sign at a branch; [local lift register](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/fermat_wieferich_order_20261014e.md) separates the current residue from its future lift. The [nested relative-register basin gates](https://github.com/eliottcassidy2000/math/blob/c9e00274a8976c24b146286856780b515ac03da2/research/ramanujan-collatz-nested-minus-basin-gates-third-cycle-and-loop-fence.md) likewise preserve a signed lift, but are a different dynamical construction.

Next: characterize order-32 gates and exact order-sixteen census by a lower-genus character sum, not a generic assertion that repeated Paley triangles are independent. No BSD, abc, or GRH claim.
