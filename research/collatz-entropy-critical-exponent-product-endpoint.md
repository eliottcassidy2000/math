# Critical exponent attained in the cycle product when B exceeds the ternary scale times log k

Companion to the [uniform entropy circulation penalty](https://github.com/eliottcassidy2000/math/commit/d2ef0cd9954d11c0c609c34001f3b5cc8b629a68), and independent parallel entropy argument in Plasma. The previous actual-cycle bound gave every subcritical exponent. Retaining the empirical occupancy logarithm, rather than truncating to a typical set, gives a critical exponent with a precise log term in the denominator.

For an actual primitive positive cycle, k distinct odd sites a_i>=B, mean valuation lambda=n/k, set G=lambda log lambda−(lambda−1)log(lambda−1). For q=3^r and c_u the number of sites in each residue mod q, the empirical pi_u=c_u/k satisfies H(pi)<=r G by ternary contraction of r old steps. Thus if C is the occupancy of the residue of a uniform marked odd site,
    E log C = log k−H(pi) >= log k−r G.

All c odd integers in a residue are separated by at least 2q. In increasing order their heights relative to B are at least 0,2q,...,2q(c−1). For c>=2, at least c/2 of them have excess >=q(c−1). With f(x)=log(1+1/(3x)), f(B)−f(B+t)>=t/[4B(B+t)] for B>=1. Therefore the total product loss from the all-B envelope is at least
    k/(8B) E [ q(C−1)/(B+q(C−1)) ].
For every integer 1<=c<=k,
    log c <= ( B/q + log k ) q(c−1)/(B+q(c−1)),
since log c/(c−1)<=1 for c>1, with both sides zero at c=1. Combining gives the exact finite lower bound
    k log(1+1/(3B)) − (n log2−k log3)
      >= k q (log k−r G)_+ / [8 B (B+q log k)].
It requires no relaxation, independence, or expansion of f.

Choose r=floor((log k−1)/G) for k>=3. Then log k−rG>=1 and q is within fixed multiplicative factors (depending only on G) of k^(log3/G). Consequently, when lambda approaches L=log_2 3 and B≫log k, we have G(lambda)=G(L)+O(1/B) by the exact product identity; hence q is within constant factors of k^a, a=log3/G(L)=1.0526808586... . This proves the critical-scale bound
    k log(1+1/(3B)) − (n log2−k log3)
        = Omega( k^(1+a) / [ B (B+k^a log k) ] )
for large k and B≫log k. In particular for B≫k^a log k the exponent 1+a=2.0526808586... is attained with *no* exponent loss and no logarithmic loss in the quadratic denominator. Near B~k^a this bound retains a 1/log k cost, rather than asserting an unrealized uniform sharp coefficient. It complements the subcritical uniform bound, which may be stronger when B is small.

The same occupancy entropy directly gives sum(a_i−B)>=q k(E C−1)>=q k(exp(log k−r G)−1), hence the critical excess-height exponent already without the product expansion under the same B≫log k condition. This does not settle the relation between minimum and period required to rule out cycles.

The [second-moment ledger](https://github.com/eliottcassidy2000/math/commit/28cdf1370da7f0bae639915852f031921e430b15) and [stationary grid entropy theorem](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-stationary-grid-half-log-deficit-via-solenoid-overlap.md) likewise convert an entropy deficit into an observable concentration price. Here the occupancy logarithm, not only the collision count, controls the saturating actual product loss.