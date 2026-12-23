# Rank-switch bands: diameter-free cubic collar read and spectral seam budget

23 Dec 2026. Extends [Shannon's geometric-shore theorem](https://github.com/eliottcassidy2000/math/commit/549455b348cb2e02ceb45621495e17efd3cdb97f) by replacing propagation across the triple graph with an exact local test on every factor. This does NOT require a diameter bound. Its conclusion isolates the only possible rank-changing labels; it does not alone prove the stronger coverage-to-core step.

Let distinct positive labels form triples with fixed sum S=3Q and products in [P,P+H]. All labels occur. For actual prime factors labels are distinct odd integers. Within each triple, ranks 1,2,3 are increasing. Write

    f(x)=x²(S-2x)=Q³-(x-Q)²(3Q+2(x-Q)).

For x in a triple with others y,z and product M, the exact identity
    x(x-y)(x-z)=M-f(x)
shows that x is an endpoint rank iff M>f(x), and is the median iff M<f(x). Equality cannot happen for distinct positive labels.

Consequently define two named switch bands
    A_-={x<Q: P<f(x)<P+H},
    A_+={x>Q: P<f(x)<P+H}.
A label below Q can be only low or middle, and above Q only middle or high. Exactly at Q it must be the middle (unless all three equal, excluded). Thus **every low/middle rank-switch lies in A_- and every middle/high rank-switch in A_+**. The exact bands depend only on the two scalars S and [P,P+H], not on graph diameter or previous choices. Mere membership is necessary, not sufficient for actually switching.

### Exact nullity consequence
If either band contains no actual label that changes its rank, then one endpoint role is globally fixed. Put +2 on that endpoint shore and -1 on the other two; every triple sums to zero. This vector and the actual centered label vector x-Q are independent, since each triple contains two distinct labels on the double shore. Hence incidence nullity>=2. If both bands have no switching label, all three ranks give two independent zero-sum shore vectors; the centered label vector is a third direction as long as there are more than three labels (any nontrivial connected linear component). In particular nullity<=1 requires **at least two different physical switch labels, one in each band**, not merely a single ambiguous comparison.

### Physical band capacity, no D

Assume the thin sum-locked collar lies in [Q/2,3Q/2] and D0=Q³-P-H>0. On either switch band,
    |x-Q| >= sqrt(D0/(4Q)),
    |f'(x)| = 6x|x-Q| >= (3/2)sqrt(Q D0).
The bands are intervals on their respective monotone branches. Their intersected lengths are at most 2H/(3sqrt(QD0)); an interval contains at most 1+H/(3sqrt(QD0)) distinct odd primes. Thus even without diameter each low-nullity core requires actual prime labels in two tiny, explicitly computable critical intervals. When either interval misses the allowed residue wheel, the corresponding shore is automatically certified. The bound is strongest away from the near-triple-root regime D0=0; the exact test still holds there. This is a different, complementary statement to the sqrt(D H/y) propagation estimate.

## Spectral version for a cubic square incidence core

Suppose every factor occurs in exactly three triples, B is the v by v incidence matrix with rows labels and columns triples. Let k_-,k_+ be counts of actual ambiguous labels on the two branches, k=k_-+k_+. Assign to each label its majority rank among the three incidences. Each ambiguous label then contributes at most ONE wrong incidence, because it can have at most two possible ranks. Unambiguous labels contribute none. Let n_r be the count of labels assigned rank r. Since every actual triple has one of each rank and each label occurs three times,
    |3n_r-v|<=k, hence n_r>=(v-k)/3.
Define L_e=#assigned low labels in e-1, U_e=#assigned high labels in e-1. Both entries are in {-1,0,1}: only low and middle can become low, only high and middle can become high. The exact two-register edge discrepancy is
    B^T f_c(e) = (c_1-c_2)L_e+(c_3-c_2)U_e,
where f_c assigns coefficient c_r to each nominal rank and c_1+c_2+c_3=0.
The marked seam energies obey
    ||L||²<=k_-, ||U||²<=k_+, |<L,U>|<=min(k_-,k_+).
Indeed every nonzero entry requires a wrong incidence of its corresponding type, and such entries can be paired with distinct witnesses on their shore. Thus the two-by-two matrix of actual switch overlaps is a complete residual read for either rank contrast; keep it instead of their sum.

For any c in the two-dimensional color plane, the residual is nonzero on at most k triples, and on each its coefficient vector (L,-L-U,U) has squared length <=6. Thus ||B^T f_c||²<=6k||c||². Also ||f_c||²>=((v-k)/3)||c||². Whenever k<v, min-max gives the second-smallest Gram eigenvalue
    lambda_2(B B^T) <= 18k/(v-k).
The exact Gram singularity already comes from x-Q; this additional near-zero test is rank-independent and says a low-nullity core with a positive gap must pay a macroscopic count of actual switch-band primes. E.g. lambda_2>=gamma>0 implies k>= gamma*v/(18+gamma). No hidden estimate of graph diameter or uniform spectral gap is assumed.

The actual two-channel matrix may give a sharper certificate: Rayleigh on any c in the color plane can be evaluated exactly from the 2x2 L,U Gram and diagonal n_r. If a channel vanishes identically, the corresponding global shore kernel is exact. If both vanish, obtain both. Thus failure of a coarse geometric shore is not lost information: move the actual rank switches into the finite signed seam.

## Archive transfers
- [Affine odd-height crossing envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-affine-odd-height-envelope-and-carry-debt.md): here f(x) is the exact switching threshold, rather than a brute-force path bound.
- [Wider cap jumps and shell mesh](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-jump-witness-collisions-monotone-shell-mesh.md): physical boundary counts price the exceptional layer rather than extending the entire collar.
- [Centered lift elliptic trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-lift-moment-elliptic-trace-readout.md): the two branches keep the named sign before reading a compressed moment. Here the two-by-two Gram is an exact correction to the coarse color space.

This isolates a concrete next target: bound the two switch-band prime counts relative to v in actual low-nullity cores. It does not establish that an Andrica failure creates a sum-locked core.
