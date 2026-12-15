# The tetrahedral five-label stencil: where the weights 3 and 5 first differ

## Put the parent mark on a dart, not on a vertex of Petersen

Use five labels. At a vertex (b) of (K_5), the four labels other than (b) are the vertices of a tetrahedron. After arriving from (a), the marked port is (a), and the other three ports are the three legal continuations (c). Starting with a marked dart, the nonbacktracking address tree is the ternary Berggren tree as an address tree: assign its three named child maps to the three continuing ports at each vertex. This does not give the integer triples an (A_5) action.

Here is a different output on exactly the same local input ((a,b,c)): send it to the complementary pair (D=[5]\\setminus\\{a,b,c\\}). At fixed ((a,b)), this bijects the three children with the three Petersen neighbors of \\(\\{a,b\\}\\) in the disjoint-duad graph. Equivalently a Petersen edge is one missing label (five choices) and a perfect matching of the other four labels (three choices), giving exactly 15. The bijection is equivariant in all five labels. The two outputs have different next states, so this is a one-fork bijection, not a conjugacy of the two tree dynamics. Indeed Petersen nonbacktracking subsequently gives two continuations. Disjoint duads are adjacent and intersecting distinct duads have exactly one common neighbor, the complement of their union, so this is the cubic diameter-two Moore graph on 10 vertices. The pentagon is the degree-two, diameter-two case. The dodecahedron is the oriented twofold cover, by the [prior cuff construction](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/05-knowledge/results/shannon_petersen_dodecahedral_cuff_cover_a5_pants_20261212.md), not the cubic Moore graph itself.

## The odd center weights: exact 2-primary classification

On the 20 ordered darts put (B_{ab,bc}=1) for (a\ne c), all other entries zero. This is one specific integral lift of the local Boolean stencil: XOR three outgoing ports and the center. Write (T_w=wI+B), (w) odd, (w\ge3). Thus (T_3=T_5\pmod2).

**Theorem.** The positive 2-primary Smith exponents over the integer lattice are four copies of (v_2(w^2-1)), and the two further exponents
```
v2(w+1)+1,    v2(w²−1)+v2(w+3)−1 .
```
In particular they are (3,3,3,3,3,3) at weight 3 and (2,3,3,3,3,5) at weight 5. Over mod 2 and mod 4 the two matrices are equivalent under invertible row and column changes; modulo 8 is the first kernel-size distinction (2^18 versus 2^17). Modulo 16 the total counts agree again; modulo 32 they separate 2^18 versus 2^19. Literal entries already differ mod 4, which is not the basis-free distinction. The first separation lives solely in the translation-invariant dart chart; the other four charts have identical exponents for these two weights.

**Proof.** Label (K_5) by the additive group of \\(\\mathbb F_5\\), and write darts ((a,a+d)) with (d\ne0). Extend \\(\\mathbb Z_2\\) unramified to include fifth roots and Fourier-transform in (a). The transform is integral invertible because 5 and differences of distinct fifth roots are units. This extension preserves Smith exponents. At root (q), the four-by-four block is (wI+D(J-R)) with (D_{d,d}=q^d), (J) all ones, and (R:d\mapsto-d). Then ((DR)^2=I). The determinant lemma for the rank-one term (DJ) yields
```
det block = (w²−1)(w²+3+w sum_{d≠0} q^d).
```
Indeed invert (wI-DR) as ((wI+DR)/(w^2-1)), and contract it with (D\mathbf1) and \\(\\mathbf1^t\\); this gives ((w\sum q^d+4)/(w^2-1)). For a nontrivial root the second factor is odd. Modulo 2, a kernel vector satisfies (x_d+q^dx_{-d}=q^d S), (S=\sum_d x_d). Applying the (-d) equation shows ((q^d-1)S=0); hence (S=0). This leaves two opposite-pair variables with one nonzero linear relation, so the block contributes one positive exponent.

For (q=1), order the ports by opposite pairs. The diagonal entries are (a=w+1); within-pair off-diagonal entries are zero; all cross-pair entries are one. Its rank mod 2 is two. Its three-by-three minors have absolute values among (a|a^2-2|,2a,a^2) (the three cases delete the same index, two partner indices, or indices from different pairs). Their minimum 2-valuation is (v_2(a)+1). The determinant is ((w^2-1)(w+1)(w+3)), proving the other exponent. The full determinant also agrees with [the Ihara–Bass formula](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/article/spectral-gap-in-random-bipartite-biregular-graphs-and-applications/FF0544B9780460143733B7A5317D6CC1).

## Which geometry is genuinely the same?

For a regular map with (p)-gonal faces and vertex valence (q), corner curvature has the sign of (1/p+1/q-1/2). In the Euclidean plane the equality pairs are (3,6), (4,4), (6,3): triangular and hexagonal exchange under duality, square stays. The positive pairs are (3,3), (3,4), (4,3), (3,5), (5,3): tetrahedron stays, cube/octahedron and dodecahedron/icosahedron exchange. Thus the exact involution count is 1+2 versus 1+2+2, but there is no canonical duality-preserving injection carrying each planar tiling to a specified solid. The same calculation for (p=3) admits valences 3,4,5 on the sphere and hits the flat boundary at 6. The Petersen girth-five and dodecahedral pentagonal faces belong to the last pair, not to the Euclidean square chart.

For prime cycle length (p), a different test really singles out the Fermat shape: a regular (p)-gon is straightedge-and-compass constructible iff the real cyclotomic degree ((p-1)/2) is a power of two. Necessity follows from the quadratic construction tower; sufficiency follows because the real cyclotomic Galois group is cyclic, so an index-two chain exists. Primality forces the exponent of 2 in (p-1) to be a power of two (otherwise factor (X^k+1) for odd (k>1)). This admits the five known Fermat primes, and any additional Fermat prime would pass too. A center-weight stencil actually sees something else: on an odd cycle, (wI+X+X^{-1}\bmod2) is singular iff the length is divisible by 3, since (X^2+X+1) vanishes precisely at the primitive cube roots. Among odd prime cycles it flags only 3. To capture Fermat shape one needs the whole multiplicative action, not this one additive stencil.

## Archive bridges used

- [Cut-code allocation](https://github.com/eliottcassidy2000/math/commit/e0aed462816c25132a6679b65f5a0ff3c69ae): encode the chosen continuation by the marked-port edge in the local (K_4) before forgetting its origin; the other two ports form its complementary edge in the matching.
- [Nonretracting Kummer sign](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33): use the integral saturation defect, not rational rank or the mod-2 shadow, to read the obstruction.
- [Fixed wheel is not a section](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7): a finite wheel computes these local return fibers exactly but does not constrain global Fermat factorization or Berggren integer heights.
- Starting points: [three Rule 90 ledgers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-three-integral-ledgers.md), [four-zero Berggren chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md), and [27-word Berggren closure](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/05-knowledge/results/berggren_27_catalan_petersen_closure_20261208/README.md).
