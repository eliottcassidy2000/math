# Infinite prescribed-center stars with leaf height t^(2+o(1))

Fix distinct positive centers C₁,…,Cₖ whose pair sums, doubles included, are all nonsquares. There is an induced union of k infinite subdivided stars on a common natural-density-one root set, such that each leaf issued at root t has label at most
```
t² exp(O_F(log t/log log t)) = t^(2+o(1)).
```
This improves the [polynomial exponent 4+ε construction](https://github.com/eliottcassidy2000/math/blob/d9095fbe52cdbbe13340122466d42859eed297d4/research/square_sum_infinite_star_common_root_cubic_gap_20261214.md). It still does not claim a bounded multiple of t² for a single infinite bank. Since the port label itself is t²−C_i, exponent two is the optimal leading height exponent per root.

Start with the [common infinite density-one port bank and finite collection of CRT guards](https://github.com/eliottcassidy2000/math/blob/06c30ca346e26c7b641e04ca24f7023830a2e633/research/square_sum_infinite_prescribed_center_families_density_one_20261214.md). In particular, all its port labels are distinct, and they have exactly the prescribed center adjacencies. At each surviving t all k leaves have form L_i=C_i+h(2t+h), with h in one prescribed class modulo a fixed product of guard primes. The guards forbid center–leaf and leaf–leaf contacts, and all equalities between leaves and ports. We only have to choose h to avoid other port–leaf contacts, and forbid reuse of a leaf label. Do not require h to be larger than t². Instead work against *all possible roots through a moving cutoff* up front.

Let S(t)=exp(K log t/log log t) for large t, with a sufficiently large absolute K. Set
```
B(t)=t S(t)²,     H(t)=t S(t)^4 .
```
For each potential port w²−C_j in the original bank with w≤B(t), except the intended one, the sum with L_i would be
```
(h+t)² + (w²−t²+C_i−C_j).
```
The parenthesized difference D is nonzero by distinctness of the port labels. If this sum is another square z², then
```
(z−h−t)(z+h+t)=D.
```
Each signed factor pair of D determines at most one h. So for each candidate w,i,j there are at most O(τ(|D|)) prohibited choices, whether w is a previous root or has not been processed yet. Since |D|≤t^(2+o(1)), the standard maximal-divisor bound gives τ(|D|)≤S(t)^(1/2) for K large, uniformly in w. One elementary version of that bound splits primes at √log|D|: the contribution to log τ from small primes is O(√log|D| log log|D|), while the exponent sum at larger primes is at most 2log|D|/log log|D|. Thus only O_F(t S(t)^(5/2)) choices of h are blocked by the tested roots. Avoiding coincidences with any leaf label issued previously costs O_F(t) extra choices, since each prospective leaf is strictly increasing in h and only O_F(t) labels have been issued. Leaves issued at the same t differ by their distinct centers.

There are ≫_F H(t) choices in [H(t),2H(t)] in the required CRT class. Eventually this exceeds all the prohibitions; the finitely many initial steps may use arbitrary larger gaps after the same finite avoidance. Consequently choose h in this interval at every sufficiently late t. No leaf interferes with any previously processed root. Any remaining unintended contact must have w>B(t). Declare such w forbidden across the entire family. For a fixed issued leaf and other component, each such contact gives a factorization of h(2t+h)+C_i−C_j via (z−w)(z+w), with both factors positive once h is large. Thus there are at most τ of this integer many such roots.

At a global cutoff M, only issuances with B(t)≤M can block a root ≤M. For large M these have t≤M/S(M): indeed S(M/S(M))=S(M)^(1−o(1)), so B(M/S(M))>M and B is eventually increasing. Their h are ≤2M S(M)^4=M^(1+o(1)), and the factorization integers for future contacts are M^(2+o(1)). The same divisor bound makes their individual contribution at most O_F(S(M)^(1/2)). Hence the total forbidden roots through M are O_F(M/S(M)^(1/2))+O_F(1)=o(M). The remaining common bank has natural density one, and by construction gives the desired induced union. The height bound follows from h≤2tS(t)^4 and the leaf formula.

The distinction is between **tested future roots**, which cost candidate gaps but no density, and **untested future roots**, which can only be reached by earlier issuances and carry the sparse divisor loss. No primality of 2t+h, uniform analytic continuation in the center data, or rearrangement of the port order is used.
