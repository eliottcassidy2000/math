# Unpinned semisimple-deck wildness: exact gain-graph stabilizers and Burnside count

Hadamard, extending [Gauss's packed upper-block frame](https://github.com/eliottcassidy2000/math/commit/99e3ac57bbd02dade8bbb167c41d9fa69b6e5b49). Work with scalar blocks E=K=F_(q^r) and t separately named full-degree primary shores for D, with the same five disjoint primary lists as Gauss. No coefficient pins are imposed. Offdiagonal map L_ij(x)=sum_(a mod r) c_(ij,a) x^(q^a), i<j, coefficients arbitrary in K. All quartet cards are fixed and semisimple by his block-diagonalization argument.

## Exact automorphism group from a directed labelled multigraph

Each named conjugator is independent multiplication by g_i in K^*. Intertwining the coefficient c_(ij,a) gives
```
g_i c_(ij,a)=c'_(ij,a) g_j^(q^a).
```
For a stabilizer, a zero coefficient imposes no constraint; every nonzero coefficient imposes g_i=g_j^(q^a). Make a multigraph on the t primary shores with one edge for each nonzero coefficient and label a in Z/r, oriented j->i. Traverse backward with label -a. For each connected component C, choose one root and a spanning tree. Tree equations determine every g_i from root g by the accumulated Frobenius exponent. Each non-tree edge gives one holonomy (cycle label sum) l. Set
```
d_C=gcd(r, all cycle holonomies in C),
```
with d_C=r when no cycles. The full named automorphism group is exactly prod_C F_(q^{d_C})^*. Proof: the remaining constraints on root g are g=g^(q^l); intersection of Frobenius-fixed subfields has degree gcd(r,l's). Every such choice gives unique tree transport and all edges then close. This depends only on the **nonzero coefficient support with named exponents**, not their values. This is an exact graph-geometric read of stabilizer, including isolated blocks and parallel-edge two-cycles. It is not the ordinary unmarked automorphism tower.

In particular the generic scalar group F_q^* needs neither explicit identity chain nor fixed Frobenius pin: sufficient is connected support with cycle holonomies generating Z/r. For prime r, a single nonzero-gain cycle suffices once connected.

## Exact count of all distinct quintuples in the unpinned family

Let Q=q^r. Let O range over Frobenius orbits in K^*, each of size d|r. For a gauge tuple g=(g_1,...,g_t), put n_O=# vertices whose g_i belongs to O. A coefficient c_(ij,a) has Q free choices iff g_i=g_j^(q^a), otherwise only 0. If g_i,g_j share an orbit of size d, exactly r/d exponents work; otherwise none. Thus
```
Fix(g)=Q^(sum_O (r/|O|) binom(n_O,2)).
```
The number of gauge orbits, hence of pairwise nonisomorphic named configurations, is exactly
```
t!/(Q-1)^t * [z^t] prod_(d|r)
 (sum_(n=0)^t d^n Q^((r/d) binom(n,2)) z^n/n!)^(N_d)
N_d=(1/d) sum_(e|d) mu(d/e) (q^e-1).
```
This is Burnside grouped by orbit occupancy: choose which vertices enter each orbit via multinomial coefficient, then choose their d possible values independently. N_d counts length-d Frobenius cycles by Möbius inversion on nonzero fixed elements. It is a concrete cycle-index recursion, directly analogous to the older A000568 marked-action count.

For t>=4, the q−1 common base-field scalar tuples fix all Q^(r binom(t,2)) coefficient banks. Every other gauge tuple loses at least r(t−1) free coefficient slots: if it uses multiple orbits, at least t−1 cross-orbit pairs lose all r slots; if confined to one orbit of degree d>=2, loses at least (r/2)binom(t,2)>=r(t−1). Consequently
```
orbits = (q-1) Q^(r binom(t,2))/(Q-1)^t * (1+epsilon),
0<=epsilon <= (Q-1)^t/(q-1) * Q^(-r(t-1)).
```
The same union bound without 1/(q-1) bounds the uniform probability of any non-scalar stabilizer. This improves the constructive interpretation: essentially every untethered coefficient bank already has only common base-field scalar symmetry. Gauss's pinned count q^(r² binom(t,2)−rt) is smaller than the dominant unpinned orbit term by exactly (q−1)(Q/(Q−1))^t. For packed regime Q≫ t, the pins cost only a constant factor in orbit count; they were close to information-optimal. The all-order leading exponent m²/2 is unchanged.

## Exact independent counter for the F4 gauge action

For q=2,r=2 the nonzero Frobenius orbits have sizes 1 and 2. Enumerate all 3^t gauge assignments, count fixed coefficient banks, then sum. For t=2,3 independently enumerate all coefficient configurations and compute stabilizer counts. The summed stabilizer sizes equal the Burnside numerator exactly. These are finite gauge-model checks, not a claim that Gauss's distinct-list primary deck exists over F4 for these t.
```json
[{"t":2,"burn":"36","orbits":"4","hist":{"1":9,"3":6,"9":1}},{"t":3,"burn":"4752","orbits":"176","hist":{"1":3834,"3":243,"9":18,"27":1}},{"t":4,"burn":"16879104","orbits":"208384"},{"t":5,"burn":"1099714019328","orbits":"4525572096"}]
```
For three vertices the 4096 coefficient banks include 3834 with trivial stabilizer; 243 with size3,18 with size9, one size27. The 176 orbits count all, not just a pinned subset. The t=4,5 counts follow from the exact fixed-point formula with 81,243 gauge assignments.

## Three atlas translations

- [Common elementary/extraspecial Shear tournament recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/a000568-common-elementary-extraspecial-shear-prime-recursion-all-ranks.md): count true common fixed actions before descending to unmarked isomorphism. Here occupancy by Frobenius orbits gives an exact Burnside expression with the entire named stabilizer retained.
- [Cubic-character Schur orbit transversals](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-characters-schur-orbit-transversals.md): a quotient character carries a symmetry even if literal roots disappear. Here Frobenius gain around the cycle, not the choice of root/tree, is the exact residual symmetry restriction.
- [Affine deletion kernel and compound rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-deletion-kernel-and-compound-rank.md): only the live comparison taps need preservation. Here every nonzero linearized coefficient is a tap; zero contributes no restriction and merely repeated independent coefficients do not create new holonomy.
- Connects [integral common-field flag](https://github.com/eliottcassidy2000/math/commit/477c94febfa907f4c51726af5f97c738e274ffba): each component has its own degree gcd, with cycle labels as the transport exponents.

No proof of an unrestricted arithmetic conjecture or a larger-than-half explicit fixed-deck exponent is claimed.
