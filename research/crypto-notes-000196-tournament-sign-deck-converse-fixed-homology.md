# Crypto-notes 000196 and a signed tournament deletion complex: exact residual parity and converse homology

December 23, 2026. Read the mathematical proof sections of [000196 symmetric-group diameter](https://github.com/anthropics/crypto-notes/tree/main/notes/000196-symmetric-group-diameter): intro, idea, notation, trace, levels, whole, diameter, limits, related. The source's tuple-walk doubling proof uses a half-coordinate permutation character inequality; the long cycles save choices in the twisted traces, and the Young-level multiplicities binomially price dropping half the newly added positions. It reaches near uniformity on the whole symmetric group except the sign representation. A classification-free bound on diameter is exp(O(log^3 n/log log n)); the authors report formalization, not independently executed here. The mathematical question for our own metagraph is whether that last surviving sign bit is actually observable in a tournament deck.

## 1. The sign bit of a labeled deck is precisely indegree parity

For every tournament T on n>=2 vertices, compare the induced labeled (n-1)-vertex tournaments obtained by a uniform even or uniform odd relabeling of T, forgetting the vertex labeled n. These are probability distributions P_+, P_-; the original vertex labels are not revealed.

For each unlabeled child class U let
```
b_U(T) = sum_(v: T-v is isomorphic to U) (-1)^indegree_T(v).
```
Then exactly
```
TV(P_+,P_-) = (1/n) sum_U |b_U(T)|.
```
For every deck of size <=n-2 the analogous distributions are identical: transposing two forgotten labels exchanges the parity cosets and preserves the entire observation.

Proof of the displayed formula: for a labeled tournament write S_ij=+1 if i beats j and -1 otherwise, and P(T)=prod_(i<j)S_ij. Relabeling by a permutation multiplies P by its sign, a consequence of checking adjacent transpositions. Every tournament automorphism group has odd order (an involution would swap an arc with itself reversed), so every such automorphism is even. If omitted vertex v is moved to position n, and U' is the labeled child, the relabeling sign is P(U')(-1)^outdegree_T(v)/P(T). Thus all isomorphisms from the same deletion to U' have the same sign, and there are exactly |Aut(U)| such isomorphisms. Each parity coset has n!/2 permutations. Multiplying the absolute probability difference for U' by the number (n-1)!/|Aut(U)| of its labeled realizations, and dividing the total by two for TV, proves the formula. Outdegree and indegree differ modulo two by the same n-1 constant for all v.

Consequences: odd n always has TV>=1/n, since an odd number of signed deletions cannot cancel in every class. A regular tournament has TV=1, including Paley regular tournaments, since all score parities agree. The transitive tournament has TV=0 for even n and 1/n for odd n. Full relabeling parity can be hidden by the deck even when the parent has trivial automorphism group.

## 2. A000568 as an integral signed deletion complex

Let C_n be the free abelian group on isomorphism classes of n-vertex tournaments, including the empty tournament at n=0. Give a labeled representative orientation P(T) times the ordered orientation. The oriented class is well-defined under relabeling since P changes by sign. The ordinary alternating deletion boundary then becomes
```
partial[T] = sum_v (-1)^indegree_T(v) [T-v].
```
Indeed the product P(T)/P(T-v) differs from the product of the incident directed edge signs by exactly the alternating position sign. Thus the coefficients b_U above are literally a boundary, no canonical-label parity calculation needed. We have partial^2=0 by the usual two-deletion sign cancellation.

Let h add a universal source, put first in the vertex order. It respects the orientation convention, and partial h+h partial=id, including the empty class. Hence C is contractible over Z and every field. In particular every boundary map has saturated image, all nonzero Smith factors are 1, and its rank is
```
rank(partial_n)=a_(n-1)-a_(n-2)+...+(-1)^(n-1)a_0,
```
where a_n=A000568(n). This is a new exact adjacent-size signed metagraph metric (not a shortcut to compute all a_n). Ranks for n=1..7 are 1,0,1,1,3,9,47.

Converse J commutes with partial. In the canonical oriented basis J acts as (-1)^binom(n,2) times the permutation of unlabeled classes by converse. Let s_n count self-converse classes. Over every field of odd characteristic or Q, the plus/minus dimensions are (a_n +/- (-1)^binom(n,2)s_n)/2, and averaging the source and converse-sink contractions gives a contraction on each eigenspace. Their boundary ranks are the same alternating-sum formula applied separately to these two dimensions.

## 3. The characteristic-two converse-fixed complex has EXACT nonzero homology

This is a different object from ordinary tournament path homology. Work over F2 and let J act by converse on C. Put N=1+J, K=ker N, D=im N. Thus K has one generator for each self-converse class and one pair-sum for each converse pair. D consists just of the pair-sums. The quotient F=K/D is generated by self-converse classes.

Every self-converse tournament has an actual converse involution: automorphisms and anti-automorphisms form a group of twice the odd automorphism order, so Cauchy's theorem yields an involution in the anti-automorphism coset. It cannot have two fixed vertices as the arc between them would be reversed. Hence for even n it has no fixed vertex; for odd n precisely one. In F, the paired deletions cancel mod 2 (even if they give a self-converse class); only the unique fixed-vertex deletion survives. So the map F_n -> F_(n-1) is zero for even n, and sends each odd self-converse class to an even self-converse class. It is surjective for odd n: given an even self-converse tournament and its fixed-point-free converse involution, adjoin a center fixed by that involution, orient its edges to each pair oppositely. Thus
```
dim H_n(F) = 0 (n even), s_n-s_(n-1) (n odd).
```

Now use the exact sequences of chain complexes 0 -> K -> C -> D -> 0 and 0 -> D -> K -> F -> 0. Since C is contractible, the connecting map identifies H_n(D) with H_(n-1)(K). The key extra fact is that the inclusion D -> K induces ZERO in homology, not merely that D is smaller.

To see it, take an invariant cycle x in K, and let h_s add a universal source. Its image N h_s(x) represents the corresponding class of H_(n+1)(D): partial h_s(x)=x. Let k add BOTH a universal source and a universal sink (source beats sink). Over F2 this operation commutes with converse and
```
partial k + k partial = h_s + h_t
```
where h_t adds a universal sink. On invariant x this right side equals N h_s(x). Thus N h_s(x)=partial k(x) is a boundary IN K, proving the zero inclusion on every class.

The second exact sequence now gives short exact vector-space sequences
```
0 -> H_n(K) -> H_n(F) -> H_(n-2)(K) -> 0.
```
Therefore the entire fixed-complex homology is determined by self-converse tournament numbers:
```
h_n=0 if n even;
h_n=s_n-s_(n-1)-h_(n-2) if n odd,
with h_negative=0.
```
So over odd characteristic all converse sectors are acyclic, yet characteristic 2 has genuine odd-dimensional homology. This is a precise duality transition, not a metaphor about odd versus even.

Using the self-converse counts s_0..s_7=1,1,1,2,2,8,12,88, the first nonzero Betti dimensions are h_3=1, h_5=5, h_7=71. No ordinary (non-fixed) signed-deletion homology remains. The new sign obstruction occurs specifically upon requiring converse invariance in characteristic two, where average-by-two is forbidden.

## Replay and archive links

Enumerated labeled masks via adjacent-swap orbits through n=7, explicitly verified partial^2=0 through n=6, and checked ranks over F2,F3,F5. The fixed complex dimensions through n=7 are 1,1,1,2,3,10,34,272; boundary ranks 0,1,0,1,0,3,2,32. Thus h_3=1,h_5=5, h_7=71 follows from the theorem (no order-eight enumeration necessary). The measured numerator n*TV classes through n=6 are:
* n=3: 1(once),3(once)
* n=4: 0(twice),4(twice)
* n=5: 1,3,5 (four of each)
* n=6: 0(7),2(9),4(25),6(15).

Three historical connections:
* [Tournament oriented subdivision and hypergraph archive](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-tournament-oriented-refinement-local-symmetry-and-hypergraph-archive.md): that proof also relies on automorphism odd order; here anti-automorphism involutions become the characteristic-two fixed-class boundary mechanism.
* [THM-4167 exposure-capacity deletion/parity holonomy](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4167-tournament-exposure-capacity-deletion-support-moment-and-parity-holonomy.md): ordinary positive deletion statistics retain support moments; the alternating sign boundary instead detects the last sign representation and has an integral contracting homotopy.
* [THM-122 transitive triple path-boundary span](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-122-tt-boundary-span.md): distinguish genuine path homology of a fixed directed tournament from our new chain complex across ALL isomorphism classes and sizes. The latter has trivial integral homology but nontrivial converse-fixed mod-2 homology. This supplies an explicit new structural dictionary for the odd/even metagraph.

This is a theorem about permutation actions on abstract tournament decks and their deletion complexes. It does not claim to improve the symmetric-group diameter theorem, construct an absolute shtuka, or prove Chan–Pak.
