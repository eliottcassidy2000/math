# Exact prime-module recursion for every odd regular action, with an equal-cycle-index comparison at p⁴

Extend [Erdős's p³ Heisenberg versus elementary-abelian comparison](https://github.com/eliottcassidy2000/math/blob/383f21bd69c3917dcf869c9ab328eed079b1ab09/research/erdos-a000568-equal-cycle-index-different-prime-tournaments-heisenberg-p-cubed.md). These are fixed-action labeled Cayley tournaments, not the unmarked sequence A000568.

For an odd finite group G put B(G)=2^((|G|−1)/2), P(G)=#prime G-invariant tournaments, and Q(G,K)=2^((|K\G/K|−1)/2) for K a subgroup. Then for every nontrivial odd G,
    P(G)=B(G)−Σ_(1<K<G) P(K) Q(G,K).
Even the whole module-chain histogram has a one-step recursion. For each G-invariant tournament T let L(T) count its nontrivial proper subgroup modules through the identity, and let M_G(z)=Σ_T z^L(T). Then
    M_G(z)=B(G)+(z−1)Σ_(1<K<G) Q(G,K) M_K(z).
These are exact recursions over actual subgroups and double cosets, rather than element-order counts.

## Proof

Every vertex-transitive tournament is strongly connected: the ordered condensation cannot be permuted transitively unless there is just one strong component. Any decomposable strongly connected tournament has disjoint maximal proper modules, since overlapping maximal modules would cover the entire tournament and force a transitive three-block cut. Under the regular G action such a block through 1 is a subgroup. Moreover every subgroup module K is strong: the induced Cayley tournament on K is strongly connected, and an overlapping module forces a one-way cut inside K (take a vertex outside K in the overlap partner, then compare with K's two pieces). Thus all proper nontrivial subgroup modules through 1 form a single chain.

For a given K module, orient inside K arbitrarily, and independently choose one of each inverse pair of nonidentity K-double cosets outside K. These are the allowed outside orientations: left translations give right-coset consistency and inversion gives the other side. An inverse-self-paired nontrivial double coset would give a self-paired orbital on G/K and an odd-order element swapping two points, impossible. Hence precisely Q(G,K) outside choices. A module K is the minimal nontrivial subgroup module iff its own restricted tournament is prime: any smaller module inside K is also a module globally, since the rest of G sees K uniformly. Every decomposable board has a unique such minimal K, proving the first recursion.

For the polynomial, count marked chains of r distinct proper modules. Their largest K contributes Q(G,K) times the number of r−1 chosen module marks inside K. Thus the binomial-moment generating polynomial M_G(1+t) has the asserted convolution with factor t. Evaluation at z=0 is the prime recursion again.

## p⁴ comparison

Let A_4=C_p⁴ and G_4=UT_3(F_p)×C_p, p odd. They both have exponent p, so their entire regular elementwise cycle inventories coincide. Put B_k=2^((p^k−1)/2), P_1=B_1, P_2=B_2−(p+1)B_1² and P_A3,P_H3 as in Erdős's p³ formulas. The decomposable counts are

    D_A4 = [4 choose 1]_p (P_1 B_3 + P_A3 B_1)
                 + [4 choose 2]_p P_2 B_2.

For G_4 let Z be its 2-dimensional center, z its commutator line. Write the group in additive class-two coordinates, with product x+y+[x,y]/2; subgroups are exactly bracket-closed subspaces, since p is odd. For any subgroup K denote by u the dimension of its image in G/Z and w=dim(K∩Z). For fixed projected U and central W, count graphs U→Z/W: p^(u(2−w)). If u=2, W must contain z. This yields:

| subgroup type | number | double coset count |
|---|---:|---:|
| central line | p+1 | p³ |
| noncentral line | (p+1)p² | p(2p−1) |
| central plane or plane containing z | 1+p(p+1) | p² |
| nonnormal plane | p²(p+1) | 2p−1 |
| abelian hyperplane | p+1 | p |
| Heisenberg hyperplane | p² | p |

For the nonnormal entries u=1, z not in K. Among k∈K, p^w central elements fix every coset and other elements' conjugacy classes have exactly one of their p elements in K. Burnside gives p^(4−|dim K|) [1/p+(1−1/p)/p] = p^(2−dim K)(2p−1). Normal entries are obvious indices.

Hence
    D_G4 = (p+1) P_1 B_3
           +(p+1)p² P_1 2^((p(2p−1)−1)/2)
           +[1+p(p+1)] P_2 B_2
           +p²(p+1) P_2 2^(p−1)
           +(p+1) P_A3 B_1 + p² P_H3 B_1.

For p=3 exactly D_A4=1,277,440 and D_G4=282,112 out of the common 2^40=1,099,511,627,776 fixed boards. Thus prime counts 1,099,510,350,336 versus 1,099,511,345,664. At p=5 the respective decomposable counts are 5,755,384,151,009,959,172,096 and 682,529,530,730,251,972,096. The asymptotic decomposable ratio is again 2p, coming from normal lines and hyperplanes rather than the number of elements of order p.

### Independent subgroup/double-coset replay at 81

Generate every linear subspace of F_3⁴ by adjoining one vector to the previous rank. Retain those closed under [x,y]=(0,0,x_1 y_2−x_2 y_1,0), or all for A. For each nontrivial subgroup G in increasing order, partition its elements into K g K for every nontrivial proper subgroup K. Use the above scalar recurrence with BigInt. The elementary case has 212 subgroups including 1 and G, with 40 lines, 130 planes, 40 hyperplanes; the Heisenberg product has 104, with 40 lines, 49 planes, 4 abelian and 9 Heisenberg hyperplanes. Both independently evaluated decomposable counts match. This is a subgroup replay, not enumeration of 2^40 boards.

## Three fresh archive lenses

- [October marked-join recurrences](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/sha_marked_join_f1_20261029/JOIN_RECURRENCES.md) retain the physical port while composing alternating blocks. Here the subgroup K marks the composition site, and the exterior double coset factor retains that same port.
- [F27 Frobenius boundary](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/charged_recurrence_memory_20261028/FROBENIUS.md) shows canonical root-action histograms produce different exact recurrences; here elementwise root cycle histograms agree but subgroup double cosets modify the prime-board recurrence.
- [Prime-power tournament frame collapse](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/first-25-prime-power-tournament-frame-collapse-general.md) recovers lexicographic layers from actual module chains. This recursion works with nonnormal K and thus with genuinely nonregular quotient actions, which a pure digit factorization would miss.

No unmarked A000568 formula or general Chan–Pak coverage is claimed.
