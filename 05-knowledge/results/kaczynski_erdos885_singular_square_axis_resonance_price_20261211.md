# The square-node price of the first #885 resonance

Euler and Hadamard computed the free-node price of the first resonance; Shannon's square factorials give a separate constraint. On a **singular square axis** the first resonant sum cannot occur at minimum square spacing. For odd p the exact extra square Vandermonde cost is m at p^m original nodes (the same number as for free nodes, but via a different allocation). At 2 it is h+1 at 2^h nodes, one digit more than for free nodes.

Consider the local square axis \(y_i=d_i^2-d_0^2\) with cluster depth \(s_y=2j\) and \(v_p(d_0)\ge j\). All d_i are then divisible by p^j. After dividing by p^(2j), the nodes are translated squares, and the first normalized Möbius sum modulo p is their sum scaled by \(R^{-1}\), with the anchor translation contributing zero for a p-power number of nodes. We assume the usual common nonzero root branch, so R is a p-adic unit square. This analyzes the singular square rail; at odd p a cluster deeper than twice the anchor valuation is locally a freely varying unit square chart instead.

## Odd p: cost m and a realizable resonant digit

Let n=p^m and a=n/p. Among all square packets the minimum class occupancy is a in the zero branch and 2a in each nonzero square class. This follows directly from the marginal costs. In a unit square class its downstream nodes are unrestricted in a p-adic ball, so adding after k nodes costs
\[
 U(k)=k+v_p(k!).
\]
In the zero class the downstream set is p² times squares; the square factorial formula gives marginal \(2k+v_p(k(2k-1)!)=U(2k)\) (with zero marginal at k=0). At the stated allocation every next marginal is U(2a), and the largest used marginal is U(2a−1). Their difference is \(1+v_p(2a)=m\). Therefore **every** change of residue occupancy costs at least m, and a single transfer out of a unit class attains exactly m, into any different square class, provided each downstream packet is kept optimal.

For p≥5 the normalized square sum at the minimum is zero mod p, because the uniform positive-square rails have multiplicity divisible by p if m≥2; for m=1 the sum of quadratic residues is also zero. For p=3 it is zero for m≥2. In the active singular setting of the first odd-prime resonance, m=s_y is even and positive, so m≥2. Thus the minimum packet cannot itself supply the nonzero sum on that axis. To create the required digit \(S_y=2\), choose a transfer between square classes with difference \(2R\). Such classes exist: after scaling by the square R, solve \(b^2-a^2=2\) mod p by factoring (b−a)(b+a)=2, with a≠0. At p=3 take a=1,b=0; for p≥5 at most two of the p−1 factor pairs have a=0. Transfer one node from the nonzero source class to the target class. This preserves optimality inside each branch and pays exactly m. With the other axis sum zero (or inactive), this is the first anchored resonance of the common-branch analytic kernel.

## Dyadic price: the two directions differ by two digits

Let n=2^h, h≥2, and a=n/2. The odd squares form 1+8 Z_2 and have marginal \(O(k)=3k+v_2(k!)=4k-s_2(k)\). The even squares form 4 times the full square rail; the square factorial formula gives marginal \(E(k)=4k-s_2(k)-1\) for k≥1 and zero at zero. The minimizing allocation has a points in each rail and even normalized sum, since a is even. The exact marginal gaps for a single transfer are
\[
 E(a)-O(a-1)=h+1,\qquad O(a)-E(a-1)=h+3.
\]
Convexity of the two marginal sequences makes every further imbalance more expensive. Consequently the exact cost of an **odd normalized square sum** is h+1, attained by moving one odd-rail point to the even rail; the reverse move also flips parity but costs two digits more. At the first dyadic resonance h=m−1, a singular active square axis pays m, rather than the free-node m−1.

These are sharp local spacing charges in the analytic square-node model. The conditions do not assert existence of coupled integer square-root grids or unrestricted higher Hensel lifts with the same square packet.
