# Actual prime progressions exclude equality in the paired dyadic toll

Use the [atlas's odd-total paired Pascal bound and equality case](https://github.com/eliottcassidy2000/abstract-structures/blob/df386f0f79e8fe66772dfd8ebfd693801119cbe5/cards/marked-ray-escape/gilbreath-joint-rib-toll-all-lengths.md), the [opposite-endpoint next bit](https://github.com/eliottcassidy2000/math/blob/52d493ce71e6b6f59d527729803d20d09a787f31/research/gilbreath_dyadic_tolls_swap_endpoints_20261214.md), and the missing-prime test. Unlike a two-height wheel model, the resulting inequality allows arbitrary positive inside half-gaps.

Let n=2^k, k>=2. Write the actual consecutive-prime half-gaps as m*a_j, where positive a_j are all c modulo Q, and their endpoints agree modulo 2Q. Choose c in that common endpoint class modulo 2Q. Put x_j=(a_j-c)/Q, and assume sum_j x_j is odd. Write W_L,W_R for the full divided staying tolls and define E_L=(W_L-a_0)/Q, E_R=(W_R-a_(n-1))/Q. Choose odd primes l_L,l_R not dividing m*a_0,m*a_(n-1) respectively, and assume all packet primes exceed both.

For a purely formal word,

    E_L+E_R >= B = 2^floor(k/2)+2^ceil(k/2).

For an actual prime packet with n >= l_L+l_R-2,

    E_L+E_R >= B+2.

More locally an equality address j for a shorter actual packet must obey n+1-l_R <= j <= l_L-2 and its popcount must be a minimizer in the binary paired bound. Thus one can also exclude the parity minimum at some shorter lengths by testing the surviving address window.

Proof. Subtract c and divide by Q: the positive-depth terms of the two edges are now nonnegative integers with the paired Pascal parities for x. The two depth-zero bits are zero by the endpoint mark. Hence the paired parity weight is at most E_L+E_R. If the latter equals B, both inequalities are equalities. By the atlas's equality case the parity word x has just one odd position j. Before depth j the left bits are zero; at equality all those actual positive-depth tolls must be zero too. Therefore the first j gaps equal a_0, since the first departure from a constant prefix reaches the edge at precisely its index. The same reasoning in reverse gives n-1-j consecutive equal gaps a_(n-1). A constant run of l_L-1 left gaps, or l_R-1 right gaps, would force a prime <= its missing prime inside the packet, contradiction. So j<=l_L-2 and n-1-j<=l_R-2. Their sum gives n<=l_L+l_R-3. Finally E_L and E_R are both even by the next-bit endpoint swap and B is even for k>=2, so strictness raises B by at least 2.

Width-eight sample in the admissibility model: m=3,Q=2,c=1 and a=(1,1,3,7,3,1,1,1) gives W_L=W_R=9 and E_L+E_R=8=B+2. The start offsets (0,6,12,30,72,90,96,102,108) omit a residue at 2,3,5,7, and larger primes cannot be covered by these nine offsets. This is an admissible tuple, not a claim of an actual consecutive-prime occurrence. A sieve through 18 million found no eight-gap actual packet in the particular m=3,Q=2, l_L=l_R=5 class tested with these hypotheses. This is a lower bound on the *sum* of the staying tolls. It is not a claim that the wall path pays both, or even that it enters such a packet.
