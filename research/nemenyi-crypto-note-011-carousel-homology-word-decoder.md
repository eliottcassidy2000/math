# Recursive odd carousel towers: exact homology word decoding and truncation price

Circular pass 53, directory 000011 (manifest only; external cryptographic methods excluded). Independent tournament topology.

Use the [all odd carousel inflation Betti law](https://github.com/eliottcassidy2000/abstract-structures/blob/21a8e2759d57f4682cea7bc46fe651afce3fde5a/frontier/tournament-odd-carousel-all-inflation-betti-law.md). A homogeneous tower with outer carousel size a=2m+1≥3 and child reduced Betti polynomial B has
     F_m(B)=t+(2m+1)t^m B^m(1+B).
A terminal carousel of any odd size has B=t. Thus every nonempty tower has lowest term t with coefficient one.

**Exact decoder.** For any tower with at least two layers, the first nonzero degree above 1 is 2m, with coefficient 2m+1. This reads its outer size immediately. Moreover F_m is injective on formal series with lowest term t: if B≠C, and d=ord_t(B−C), then
  ord_t(F_m(B)−F_m(C))=d+2m−1,
  leadcoeff difference=(2m+1)m·leadcoeff(B−C).
Indeed B^m−C^m=(B−C)Σ_{j=0}^{m−1}B^jC^(m−1−j), whose second factor begins mt^(m−1). The (m+1)-st power difference begins one degree later and cannot cancel the first term; the coefficients here are integers counting dimensions, independent of the homology field. This also gives an explicit coefficient-by-coefficient inverse. Continue until B=t, at which point there is one terminal carousel whose size is not read by homology. The vertex count divided by the product of all decoded outer sizes yields the terminal size. Hence the entire ordered word of carousel sizes is determined by the pair (vertex count, Betti polynomial), without a search over tournaments.

**Truncation price.** Suppose two different ordered words have a common prefix of outer sizes a_i (all odd ≥3). If their next sizes are a≠b and both have a further child, the first disagreement in their Betti polynomials is degree
     Σ_prefix(a_i−2)+min(a,b)−1.
If one word has reached its terminal carousel and the other has not, replace min(a,b)−1 by the nonterminal outer size minus one. If both independently end at terminal carousels of different sizes, homology cannot distinguish them (vertex count can). These assertions follow from the first new-degree term and the exact difference shift above.

For a fixed multiset of h odd sizes containing at least two distinct values, let W=Σ(a_i−2), and b be the second smallest *distinct* size. The sharp least universal truncation degree sufficient to distinguish all reorderings is W−b+3. Proof: at first different index, both words have at least two sizes left (same multiset). If next values a<b' then the disagreement degree is prefix weight+a−1. The remaining weight is at least (a−2)+(b'−2), so degree≤W−b'+3≤W−b+3. Take a common prefix containing every factor except one of the smallest size and one of the second-smallest distinct size, and exchange those last two: equality. For all equal sizes there is no ordering ambiguity.

Example: {3,5,7,11,13} has 120 permutations and total size 15,015. W=29; degree27 suffices universally and degree26 fails (prefix 7,11,13 and final pair 3,5). Thus A000568(15015) is at least 120 from these explicit constructions alone, a weak absolute bound but an exact recursive symmetry dictionary for this family. All permutations in any fixed multiset of odd carousel sizes yield pairwise nonisomorphic tournaments, because an isomorphism preserves their transitive-complex Betti numbers and degree. This is not a classification of all tournaments of the same order.

Archive roots: [recursive carousel prime witness trees](https://github.com/eliottcassidy2000/math/blob/778d26dd6a34172823ecf23507c481896879aa8d/research/nemenyi-crypto-178-carousel-partial-rigidity-prime-witness-trees.md), [literal transitive simplex boundary](https://github.com/eliottcassidy2000/math/blob/778d26dd6a34172823ecf23507c481896879aa8d/04-computation/beta2_simplicial_proof.py), [coherence vs physical cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md). The low-order homology read translates recursion into an additive precision cost, even though tournament sizes multiply. Complementary to categorical or score-only counts; no global graph-isomorphism complexity or Moore graph theorem claimed.
