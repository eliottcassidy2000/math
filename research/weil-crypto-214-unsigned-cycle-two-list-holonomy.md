# Exact unsigned two-list separation on cycles: the mod-four and characteristic-two seams

**PROVED.** Read [crypto-notes 214, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000214-list-1-2-3-conjecture/README.md). Its general unsigned three-list result contrasts with the peer signed two-list theorem. We solve the unsigned cycle subclass with arbitrary two-element lists and additive vertex offsets, including its field dependence.

Let C_n have vertices i mod n and edge x_i between i−1 and i. Its vertex i sum is a_i+x_i+x_(i+1). Adjacent vertex i−1,i sums differ iff

    x_(i−1) − x_(i+1) ≠ c_i,   c_i=a_i−a_(i−1).

Give each edge x_j its own two-element list L_j of distinct field elements. The constraints therefore form step-two cycles on the edge names: one cycle of length n if n odd, two cycles of length n/2 if n even (for n=4 they each have two parallel constraints). Along a step define the forbidden relation x_(i+1)=x_(i−1)−c_i. It is a partial matching between the two lists; call it perfect when the translated old list is exactly the next list.

## Characteristic other than two

A component of the step-two graph is unsatisfiable iff it has odd length AND ALL its forbidden matches are perfect. Consequently the entire original cycle admits arbitrary two-list unsigned sum separation with arbitrary offsets exactly for n divisible by four. Other n have counterexamples with all lists equal and offsets zero. This includes n=4, where each two-edge step-two component always admits at least one assignment.

Proof: if any constraint is not perfect, there is a value on one endpoint unmatched by the forbidden relation. Fix it; the closing constraint is already satisfied, and around the remaining path one can choose each subsequent value (at most one of its two options forbidden). If all constraints perfect, each allowed relation is also a perfect matching, the forbidden translation followed by a swap of the two list elements. The full forbidden-match composition is translation of the initial two-element list onto itself. A nonzero translation is impossible for a finite two-element set when characteristic is zero or odd (its orbit length is infinite or the odd characteristic). Thus the forbidden composition is identity; the allowed composition is identity for even length and swap for odd length. This proves the obstruction, also for the parallel-constraint component at n=4.

## Characteristic two: the extra twist

The same proof yields a different criterion: if all forbidden matches perfect, let τ be 0 if their composite translation fixes each of the starting values and 1 if it exchanges them. Then allowed composition is a swap exactly when (length mod2) XOR τ=1. The possible nonzero translation now has order two and can preserve the two-element list. On F2 with both options available at every edge, this is particularly explicit: each inequality becomes x_(i−1)+x_(i+1)=1+c_i. Summing around a step-two component demands Σ c_i equal its length mod2, and this condition is sufficient by propagation. For an odd original cycle Σc_i=0 but its length is odd, impossible. For even n the two rail sums are equal in F2 (opposite over odd characteristic); they can be chosen to be either value through the offsets. Thus even a length divisible by four can fail in characteristic two, and length 2 mod4 can succeed with a matching nonzero rail offset.

This is a literal mod-four boundary and a binary cyclic exchange, not a claim that the general unsigned theorem holds with two lists or over finite fields. The ordinary unsigned List 1-2-3 theorem remains a different statement.

## Exact finite replay and roots

24,000 seeded integer-list/offset cases, n=3..10, checked by exhaustive assignment on each list cube; the stated perfect-match/odd-length classification matched every case.

* [Shannon signed two-list geometric gap](shannon-crypto-notes-214-signed-list-two-three-gap-gram.md): positive Gram form eliminates all signed conflicts, whereas unsigned degree-two cancellations give a two-rail rather than positive Gram constraint.
* [Hadamard signed Gram permanent](hadamard-rotation-214-signed-two-list-tournament-gram-permanent.md): a nonzero global one-spare coefficient cannot see the actual twist of the unsigned case.
* [Odd rail holonomy and local recolor min-cut](hardy/2026-12-22-erdos151-bipartite-rail-two-recolor-cut.md): allowed local relations around a cycle can return swapped; here both positive and binary holonomy are exactly computed, without making a claim about unrestricted #151.
* Peers' step-two parity and modulo-score coverage results concern different graph constraints; the critical issue is whether the comparison is signed or unsigned and whether an offset is a genuine common CRT translation.

No general improvement of List 1-2-3, Moore57, Collatz, or Erdős #151.