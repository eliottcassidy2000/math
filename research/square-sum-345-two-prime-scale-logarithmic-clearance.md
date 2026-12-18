# Two-prime scale restriction changes the clearance to logarithmic order

In the [scaled ownership repair](https://github.com/eliottcassidy2000/math/blob/e86172b582be94705efa162ef26165b6c98fbc47/research/henriksson-square-sum-345-prime-power-and-mixed-scale-law.md), let E_23(G) be the least positive normalized clearance above 18 among scales g<=G supported on {2,3}. There are effective positive constants c,C,A,delta for which
```
c (log G)^(-A) <= E_23(G) <= C (log G)^(-delta).
```
Moreover E_23(G)≪1/log G along an infinite sequence of G. This makes the difference from unrestricted G^(−1+o(1)) quantitative. It does not identify the optimal logarithmic power.

## Lower bound: the eight possible routes

In the early band put t=a/g=P/Q as before. Since Q|g and P/gcd(P,d)|g, where d=r−x is the fixed gap between the two marked labels, t=C_0·2^i3^j with signed i,j=O(log G) and a positive rational C_0 from a finite set (the prime-to-6 part of P divides d). For alpha=√(18+r)−√(18+x), the clearance is comparable to alpha−t. The linear form i log 2+j log 3+log(C_0/alpha) is nonzero, since alpha is irrational and t rational. Apply [Matveev’s theorem](https://doi.org/10.1070/IM2000v064n06ABEH000314) to these fixed positive algebraic numbers and coefficients of size O(log G). Its lower bound gives the asserted power of log G, uniformly over the finite routes and prefactors.

## Upper bound: inhomogeneous rotation, one side only

Fix route (5,16), alpha=√34−√23, beta=log 2/log 3. For any convergent h/q of beta, the q points j beta mod 1 for 0≤j<q sit within 1/q of the q equally spaced points jh/q. The maximum gap is at most 3/q, also in the translated block q≤i<2q. Choose an i in that block strictly before the marked phase log(alpha)/log(3) on the circle. An integer j>0 with j=O(q) makes i beta−j smaller than that real phase by at most 3/q. Thus 2^i/3^j approaches alpha from below at O(1/q). The valid scale g=2·2^i·3^j is at most exp(C_1 q). This proves the infinite-subsequence upper bound.

For every G use the largest convergent denominator q≤(log G)/C_1. A second application of Matveev to log 2 and log 3 gives |q beta−h|≫q^(−K), and the convergent error is at most 1/q_next. Hence q_next≪q^K and this chosen q≫(log G)^(1/K). The same arc estimate gives the uniform upper bound with delta=1/K. The fixed positive phase charge comes from the marked bridge; no unproved generic equidistribution of primes or zero claim is used.
