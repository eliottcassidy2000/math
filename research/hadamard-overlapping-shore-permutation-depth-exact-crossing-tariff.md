# Exact overlapping-shore permutation depth and crossing census

23 December 2026, mathematical pass 173, after excluding note 172 from substantive work because its specific proof uses side-channel masking constructions. The [note 173 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000173-frege-depth-hierarchy/README.md) inspires only the general question of successive bijections and the number of stages. This is a standalone finite symmetric-group result, not an analysis of secret sharing or proof systems.

Let the named sites be A disjoint union R, of sizes a,b>=1. Choose a physical overlap C subset A of size c>=1. Let G_A be all permutations supported on A and G_B all permutations supported on B=C union R. Operations at A are interleaved with B operations, starting and ending at A; charge each B operation, and allow arbitrary A operations. For an arbitrary permutation pi of all a+b sites define d(pi)=|pi(A) intersection R|, equivalently |pi(R) intersection A|.

**Theorem.** For every k>=1,

    G_A (G_B G_A)^k = {pi : d(pi)<=kc}.

Consequently the minimum number of B operations to realize every permutation is ceil(min(a,b)/c). For an individual permutation it is zero if pi fixes R pointwise, otherwise max(1,ceil(d(pi)/c)). All names and the same physical overlap C are retained throughout.

**Lower bound.** Follow actual token origins. An A operation cannot move any token into or out of R. A B operation can bring at most c tokens from A into R, since only C touches the other shore. Therefore d(pi)<=kc, regardless of choices or previously returned tokens.

**Upper bound.** Let d=d(pi). Select the d positions of A holding tokens whose destinations are in R, and the d positions of R holding tokens whose destinations are in A. Pair them arbitrarily and swap those d pairs; the resulting correct partition can be rearranged to the target by independent permutations within A and R. To perform up to c chosen crossing transpositions in one B operation, move their A positions onto distinct sites of C using an A permutation, perform the crossing transpositions in B, then undo the A permutation. This yields the desired physical swaps with no effect on other sites. Partition the d swaps into batches of size <=c. The final R-only correction commutes with the last A correction, so can be absorbed into the last B operation whenever at least one is used. When d=0 and the target changes some R position, one B operation suffices and is necessary. Thus the entire claimed set occurs.

**Exact census.** For fixed d the number of permutations crossing d tokens each way is

    a! b! C(a,d) C(b,d).

Choose source and destination sets in both shores, then biject the d crossing and a-d,b-d staying groups. Simplification gives the displayed count. Hence the number of distinct permutations obtainable with k>=1 B stages is exactly

    a! b! sum_{d=0}^{min(a,b,kc)} C(a,d) C(b,d),

and the fraction of all permutations is the corresponding hypergeometric tail. The same formula prices a fixed depth versus physical overlap: to make k B stages universally sufficient, the least permissible c equals ceil(min(a,b)/k). Matching address cardinality alone does not tell this transport cost.

For example the two equal 32-site shores of a 64-address bank require 32,16,8,4 B stages depending on whether the common physical bank has 1,2,4,8 sites. This is a literal hierarchy of named permutations, not an identity between the user's different 64-element sets. The case a=b=4,c=1 has the attainable count after one operation a!b!(1+16), after two add a!b!*36, after three add a!b!*16, and after four full S8.

**Exact audit.** Independently enumerate the subgroup products by composition for every n=3,...,7, every a and c, and all positive k through the universal threshold. 71 finite subgroup-product comparisons with exact predicted counts, no failures.

## Connections

- [Dyadic marked interval frontier](https://github.com/eliottcassidy2000/math/commit/be7b65381d235e95d636645bc0ee910e50255211): stage budgets must retain actual positions.
- [Exact complete-graph depth-width](https://github.com/eliottcassidy2000/math/commit/86134351b2267b15f5daeb1b9a49f3046d7dda89): different cut geometry produces a separate three-way depth price.
- [Exact commutator orbit budget](https://github.com/eliottcassidy2000/math/commit/71edee0fa2938eeffd9a3cf05f10b975ac839c5c): group generation and equal orbit count are not identical to small depth.
- [Triangular 64-address exact sequence of Euclid](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-crypto038-kn-duad-periodic-exact-sequence.md): equality of sizes does not identify the physically distinguished S5 action.

No claims about a secret-sharing scheme, depth hierarchy, or the general automorphism-tower halting problem.