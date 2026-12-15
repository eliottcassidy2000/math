# Bounded feedback: point rereads are redundant and full products split exactly

Continue the [sparse forest bad-syndrome decoder](https://github.com/eliottcassidy2000/math/blob/2953edce21c7d07c6194dfbdc81e9a6104367329/research/bott-sparse-mixing-final-bank-cut-only-and-np-complete.md) and the [3×8 batch calculation](https://github.com/eliottcassidy2000/math/blob/0af6b6931f5dad0aeda33266ee79c492f2767413/research/bott-mixing-forest-three-eight-exact-two-repair-batches.md). The following result holds for any allowed sparse mask, any number of repair batches, and no need to query previously recorded cross edges.

## Elimination within a batch

Use the already-spent lie budget and suppose a batch includes the test “is the pair c?” Call the rest of that batch Q; their answers on c are known in advance. For those particular Q answers and the nominal answer no to the test, run the original continuation on the truthful prospective answers of c. Extend the strategy arbitrarily on impossible branches. At most one legitimate pair c'≠c has the resulting transcript (if there is no such pair, no separator is needed). Replace the point test in this very batch by a physical tree cut separating c from c'. To decode, continue by using the old no protocol for the observed Q answers, ignoring the replacement cut, and at its leaves use the cut to distinguish c from c'. The yes branch of the old protocol could already stop because c alone gave yes. No other transcript is made ambiguous, and neither the worst-case total budget nor number of batches goes up.

Process the latest remaining point tests first, including all the point tests in the same batch one by one; no replacement introduces a new point test. This proves exact bounded-feedback redundancy, not just for one last batch or unrestricted feedback.

## Complete product, arbitrary trees

For a tree T and r batches, let D_r(T) be the minimum worst-case total of tree-edge probes to locate a vertex; D_0(T)=0 for a singleton and infinity otherwise. Then

    D_r(T)=min over edge subsets F of |F|+max over components U of T−F of D_(r−1)(U).

For two trees A,B with the full product of endpoint pairs, the exact worst-case cost is D_r(A)+D_r(B). Use induction: the first batch chooses cuts on A and B; all combinations of the resulting component signatures occur. The maximum of the two additive continuation costs is therefore the sum of their separate maxima, and their first cut sets optimize separately. The equality-test elimination justifies this even for algorithms allowed to reread old cross edges.

For a path of a vertices the exact integer expression is

    D_r(P_a)=min { Σ_i (u_i−1) : u_i≥1 integers, Π_i u_i≥a },

where there are r slots. Choosing u_i divides the surviving path into at most u_i consecutive chunks with sizes differing by at most one; the product gives sufficient resolution. Conversely on each worst-case branch take a largest surviving chunk after each cut batch. A batch with u_i−1 cuts has at most u_i chunks, so that branch needs the product condition. This covers unequal path lengths as well as powers and arbitrary finite feedback. For example D_2(P_3)=2 and D_2(P_8)=4, yielding six exactly. It also explains why the full-product parallel formulas do not extend to masking: the largest components in the two factors may no longer be simultaneously attainable, and optimizing even one sparse batch can encode an independent set.
