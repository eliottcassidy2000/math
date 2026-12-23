# The exact primitive-period spectrum of a tournament shift

2026-12-23. Rotation 181. Inspired by the symbolic-dynamics overview on missing short periods, but the following is only a theorem on vertex shifts of finite tournaments.

For a tournament T, let X_T be the bi-infinite sequences of vertices with x_i -> x_{i+1}. A period is primitive if it is the shortest positive period of a sequence. Let b be the largest strongly connected component order. Then the entire primitive-period spectrum is:
- b=1: empty;
- b=3: {3};
- b=4: {3,4,6,7} union {9,10,11,...};
- b>=5: every integer >=3.
No component has order 2. This is an exact 3-to-4-to-5 cutoff, not merely an eventual mixing bound.

Proof. Every periodic sequence remains within one SCC. The size-one and size-three cases are immediate. To handle larger SCCs, start with a directed triangle C (a nontransitive tournament has one: if no directed triangle, the orientation relation is transitive). If some vertex outside C has both in- and out-neighbors on C, insert it along an arc of C to get a directed 4-cycle. If no such vertex, split the outsiders into A dominated by C and B dominating C. Strong connectivity implies both nonempty and some arc a->b from A to B; otherwise no path can return from A to C. Then two consecutive C vertices, a,b, form a 4-cycle. This proves that any SCC of order >=4 contains a strong 4-vertex subtournament.

Any 4-cycle can be labeled 0->1->2->3->0. Rotating the labels cycles through all four patterns of its two diagonal orientations. Choose the representative 0->2 and 1->3. The deletion of 0 is transitive, and every first-return loop to 0 is exactly one of
A: 0 1 3 0 (length 3),
B: 0 2 3 0 (length 3),
C: 0 1 2 3 0 (length 4).
A closed walk corresponds to a circular word on these three named loops. A circular word is primitive as a vertex sequence iff its loop word is not a proper power (any period must carry occurrences of 0 to occurrences of 0).

Thus primitive lengths are 3,4 individually and all 3a+4b with a>=1 and a+b>=2, by using A exactly once and filling the other length-three slots with B. Lengths 1,2,5 impossible outright; length8 is only two copies of C and is not primitive. Every integer >=9 is expressible with a>=1: choose a=1,2,3,4 respectively for residues 3,2,1,0 modulo4; all necessary minima are <=12. This proves b=4.

If a SCC has order>=5, apply the insertion argument now to its 4-cycle. Mixed outside vertex inserts along an arc; otherwise there is A->B as before, so use three consecutive cycle vertices and a,b to make a 5-cycle. This supplies period5. Its induced 5-vertex tournament also contains a directed triangle since it has a directed cycle. The triangle and 5-cycle share a vertex. Concatenate them at that vertex; because the two first-return loops have distinct lengths and each appears once, the resulting period8 is primitive. The embedded 4-vertex witness supplies every other length >=3. This proves the classification.

## Exact four-vertex zeta clock
All cycles in the strong 4-vertex tournament pass through 0, so its vertex-shift zeta function is the weighted full-loop-shift zeta 1/(1-2t^3-t^4). Equivalently det(I-tA)=1-2t^3-t^4 by determinant expansion into disjoint directed cycle sets. Thus rooted periodic point counts follow the recurrence a_k=2a_(k-3)+a_(k-4) after the initial coefficients, and exact primitive counts by Möbius subtraction. (One may obtain a_k from the logarithmic derivative of the zeta function.) The two primitive missing lengths 5 and 8 have different reasons: 5 has no physical walk, 8 has only an imprimitive walk.

Exhaustive check, all labeled tournaments n=3,4,5,6 (33,864 total), computed reachability, SCC max, and primitive counts by trace of A^k minus counts at proper divisors for k=1,...,12. Every case matches, 406,368 comparisons. Largest SCC order at n6 has census 720 (1),1040 (3),2160 (4),6528 (5),22320 (6).

## Links
- Prior folded odd-cycle cyclotomic polynomials: https://github.com/eliottcassidy2000/math/commit/2deeb61d59c9b5924b7855ba961948a3087d94da . A single odd cycle has only one primitive shift period. The two different first-return 3-loops create an immediate second primitive orientation.
- Prior exact carousel marking transition: https://github.com/eliottcassidy2000/math/commit/76fbe37dbffc75f8bab0a05602d0c7c9f30f3fa2 . Unlike the binary-marking transition, here the 5 threshold already appears in the smallest strong subtournament.
- Prior triangle incidence holonomy: https://github.com/eliottcassidy2000/math/commit/0f303984f52774ef832f5b8386c1ee889966e92b . Two triangles sharing a vertex are not just an aggregate count; their named periods can be concatenated.
- Littlewood's Paley mixed-SCC fence: https://github.com/eliottcassidy2000/math/commit/296c2ecd73cedca6fd8f25c816fdc1c084a8be08 . SCC size acts as the entire period-support register for an arbitrary tournament, unlike point-count spectra within a strong component.

Only period support is classified. This does not show conjugacy from period support, prove the symbolic-dynamics source's claims, or prove Chan–Pak. The 5 and 8 pair is a different deficit family from Hamiltonian-path counts 7 and 21.
