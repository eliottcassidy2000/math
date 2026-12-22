# Four-site square-powerful CRT attraction: discriminant budget and the 3/4 tie

Extend [Heraclitus's three-site sqrt(22) law](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/research/heraclitus-erdos-three-site-critical-powerful-attraction-sqrt22.md). Define A4 for four distinct integer offsets 0=a0<a1<a2<a3<=X by the same normalized Haar Euler product, w_p(j)=1 for j=0,1 and p^(j/2) for j>=2. Put L=log X. Then

    L+(sqrt(32)+o(1)) sqrt(L)/log L
       <= log max A4 <= L+(sqrt(44)+o(1)) sqrt(L)/log L.

The lower coefficient sqrt(32)=4sqrt(2) is attained by arithmetic progressions; indeed it is sharp **within that family**. The unrestricted coefficient is not determined here. This is a limiting CRT moment, not a pointwise Erdős #367 statement.

## Why three and four are tied

Let S_p=sum_(i<j) v_p(ai-aj), so sum_p S_p log p<=6L. A cluster of m roots at one additional common level pays m/2-1 in the moment's exponent, against binom(m,2) in the discriminant. For m=3,4 the ratio is exactly 1/6 in both cases; m=2 has ratio zero. This is why a triple fork in a four-site tree cannot simply be ruled out by common-height sacrifice. In particular the global leading exponent is L, rather than L/2 as in the three-site problem.

## Local accounting

Use q=sqrt(p). First allow untruncated weights p^(v/2); this bounds the actual moment from above. Let h be the common depth of all four roots, and divide the common ball to get a split at the next digit. The untruncated common shells below h give (p^h-1)/p. Normalize the remaining contribution by p^h.

* Four singletons: 1+4/q.
* Pair(s) and singleton(s), with total additional pair depth d>=1: 1+d(1-1/p)+4/q. The discriminant has S_p=6h+d.
* Triple and singleton, with additional common triple depth delta>=1 and additional pair depth epsilon>=0 inside that triple: q^delta[epsilon+1+4/q+(1-epsilon)/p]-1/p. The discriminant has S_p=6h+3delta+epsilon.

These identities are obtained by summing depth shells. For the pair, the untruncated normalized moment is k(1-1/p)+1+2/q at common depth k. For the triple it is q^k[epsilon+1+4/q+(1-epsilon)/p]-(1/q+1/p). Substitution in the first split proves the displayed formulas. In particular for each fixed p the ratio of the untruncated moment to p^(S_p/6) is bounded independently of depths: the only polynomial factors are d+1 or epsilon+1, discounted by p^(-d/6) or p^(-epsilon/6). Finitely many small primes cost O(1) overall.

For sufficiently large p, any d>=1 or epsilon>=1 is more than paid for by the corresponding discriminant discount (use 2^n>=n+1 and p^(1/6)>3). Those configurations need no positive correction relative to p^(S_p/6). If h>=2 and there is no such extra pair depth, the upper factor is 1+4/q+O(1/p), and S_p/6>=2. If h=1, every point in the common ball has at least one root with valuation exactly 1, so actual weight there is at most q^(-1) times untruncated weight. Outside the common ball all valuations are 0. Since S_p>=6, the true moment is <=p^(S_p/6) for large p.

For h=0, if a triple shares depth delta>=2 and epsilon=0, it contributes precisely the three-site moment plus M_p-1 from the separate singleton. With S_p=3delta, the normalized ratio to p^(S_p/6) is 1+3/q+O(1/p) at delta=2 and 1+4/q+O(1/p) at delta>=3. If delta=1,epsilon=0, no two roots share depth 2, so the true normalized Euler factor is <=1. If delta=1,epsilon>=1 the discount already handles it; if the depth-one split involves pairs the earlier pair-depth bound handles it too. Four singletons with h=0 also give normalized Euler factor <=1 (all nontrivial multipliers occupy disjoint residue balls). These cases exhaust the local trees. Normalizing by M_p^4 only reduces upper bounds.

Thus for a positive correction there are two relaxed packages: (i) cost log p, gain 3/sqrt(p); (ii) cost (3/2)log p, gain 4/sqrt(p). All four-root contributions are dominated by package (ii). The error O(1/p) per charged prime sums to O(log L), by splitting at L and using harmonic bounds. There is total cost <=L. Note this is a relaxation: it does not assert simultaneous realizability of triple packages at their integer offsets.

## Upper optimization

Take Y=9L/11 and Lagrange price 3/(sqrt(Y) log Y). Buy the square package through Y and upgrade through Z determined by sqrt(Z)log Z=(2/3)sqrt(Y)log Y, hence Z~4L/11. Cost theta(Y)+theta(Z)/2=(1+o(1))L; benefit (6sqrt(Y)+2sqrt(Z))/log L=(sqrt(44)+o(1))sqrt(L)/log L. Lagrange dual bounds all other inventories to the same accuracy. Adding the discriminant leading bound L proves the upper estimate.

## Arithmetic progression lower and restricted sharpness

Use (0,g,2g,3g). For all p>3 dividing g to depth h>=2 the exact unnormalized moment is

    p^h(1+4/sqrt(p)+1/p) - p + 1 - p^-2.

Indeed the common lower shells contribute p^(h-1)-p+1-p^-2, and the split ball contributes p^h(1+4/q). The log normalized correction is 4/sqrt(p)+O(1/p) for every h>=2. Exponent-one primes spend height but give no correction (their local product has disjoint depth-two supports). For p=2,3 actual extra depths beyond h are bounded, so their log normalized factors are h log p+O(1) for h>=2; if h<=1 the whole factor stays bounded. Other primes contribute a convergent positive background product.

Choose g squared primorial through (1-o(1))L/2, and multiply by a power of 2 so X/6<g<=X/3. The main term is log g=L-O(1). Prime number theorem partial summation gives correction 8sqrt(L/2)/log L. The same cost consideration proves this constant sharp within APs: the square package costs 2log p, gains 4/sqrt(p), higher power adds no leading correction. 

## Next geometry

A primitive four-site shape can have four triple-gcd branches: after removing the global gcd these four gcds are pairwise coprime and the product of any pair divides their common edge difference. Their product is consequently <=(X/g)^2. This is exactly critical, unlike the triple case. The remaining problem is whether squareful/cubeful branch inventories can approach this product budget with sufficiently little geometric loss. The three/four tie is therefore a precise constraint on the K4 marked divisor geometry, not merely a number match.

Three archive lenses:
- [Integer book collisions from Prouhet–Tarry–Escott](https://github.com/eliottcassidy2000/math/commit/b326b29cec21a6a97ca85d311cd5b0c58dc959ac) (structural analogy: shared marked supports versus independent moment constraints).
- [Simplex-cuboid duality under tournament doubling](https://github.com/eliottcassidy2000/math/commit/4e696c02fc2433095ae27afd9e245d004376d7f5): charge the six K4 seams compared with three triangle seams.
- [Quotientope f-vectors and cube lattice](https://github.com/eliottcassidy2000/math/commit/f4c73cdf0528c8a0d2346c6e71598554ce0addda): distinguish a relaxed polyhedral inventory from realizable integral configurations.
