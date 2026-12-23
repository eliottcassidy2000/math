# 000150 — actual rough triprime guards cannot have small full-row-rank cores

Cycle 217/223. Return to Andrica directly. Uses the actual prime labels, not a wheel model. Let P large, H=2√P+1, y=P^(1/4)√log P. Let the hypergraph be the squarefree triprime composites in (P,P+H), all prime factors >y. As in 122, each edge has size3 and carrier is linear. New rank obstruction is logarithmic in P, not merely a bounded forbidden configuration.

**Theorem.** For every fixed η>0, any selected subhypergraph using v≤(1/(3 log3)−η)log P distinct prime labels has rational incidence row rank STRICTLY less than v, for sufficiently large P. In particular a hypothetical Andrica failure cannot realize a small full-rank triprime core, even if that core is Pasch-free.

Proof. Suppose incidence has full row rank. Select v independent columns and let B be their v×v zero-one incidence matrix. Each column has three ones. For log-labels x_i=log q_i−(log P)/3, the equations are B^T x=b, where b_j=log(n_j/P)∈(0,ε), ε=log(1+H/P). By integer determinant |det B|≥1 and Hadamard on every cofactor, |(B^T)^(-1)_{ij}|≤3^((v−1)/2). Thus |x_i|≤R=v 3^((v−1)/2) ε. This is a common centered cube-root strip, MUCH narrower than the crude rough-factor strip ≤√P/log P. For the stated v, R=O(log P·P^(−1/3−η log3/2)). Each prime label then satisfies q_i∈P^(1/3)[e^(−R),e^R], an interval of length 2P^(1/3)sinh R=o(1). There cannot be even two distinct integer labels there. Since every edge has three different labels, contradiction. Done.

Exact finite criterion: for an actual invertible incidence basis, if R=ε·||(B^T)^(-1)||_(∞→∞) satisfies 2P^(1/3)sinh R<2, full rank is impossible for distinct odd factors. This removes the Hadamard overestimate entirely if a well-conditioned physical basis exists. If all candidate subcores are rank deficient, further arithmetic information is needed.

## Punctured 3×3 seam
The 122 short residual theorem gains a specific trade interpretation: three positive and three negative distinct triprime edges with eight canceled role labels and a single unmatched prime on each side must have equal unmatched labels, for sufficiently large P. Match canceled occurrences across sides; linearity permits at most one link for each pair of edges, so the role graph must be K3,3 with one missing edge. The actual ratio of products is q/r≤(1+H/P)^3, and q,r≤(P+H)/y², while |q−r|≥2 if distinct odd primes. This contradicts the width (difference <2). Thus the “one-hole” K3,3 repair cannot create a new endpoint: it must be a balanced trade. The full balanced K3,3 remains possible (124), and this does not rule out every large rank-deficient guard bank.

Roots:
* [Session85 signed incidence Smith relations](../05-knowledge/results/session85_arithmetic_codes_free_bits_20261028/SIGNED_INCIDENCE_RELATIONS.md): exact row ranks and determinant factors retain actual endpoints.
* [Prime layered cyclic leg seams](./erdos-crypto-cycle-000180-prime-layered-cyclic-leg-seams.md): linked common checks must use one incidence object rather than unrelated pairwise overlaps.
* [Graphic charge bipartite odd-prime scalar plateau](./graphic-charge-bipartite-odd-prime-scalar-and-plateau.md): the common scalar obstruction depends on the actual endpoint labels.
* Hardy's interleaving veto and Cauchy's cubic trade-width result are the peer counterparts. In contrast, this theorem rules out every full-rank core up to order comparable with log P, including ones unrelated to a particular trade. Weil's multiplication/hyperbola wedge chirality also distinguishes preserving products from preserving only additive structure.

The missing step toward Andrica is to force such a well-conditioned full-rank core from complete coverage of the rough positions; this is not established.
