# Recamán landing gates, tournament halt markers, and intrinsic towers

The [Recamán landing-gate calculation](../05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) distinguishes an exact address and a set of earlier visits from merely a possible signed walk. The corresponding distinction for halting is **a computable list of correct marked stages versus the ordinary automorphism functor producing those stages**.

## A finite tournament clock with a visible halt pulse

For any deterministic machine M, at time t form its finite seeded history H_t, stopping the history at the first halt if there is one. Encode H_t by any computable injective binary encoding, read as a natural N(H_t), and let L_N be the transitive tournament on N vertices. Use the ordered tournament sum

    T_t = L_{N(H_t)} → D_t,

where D_t is a directed triangle before halt and a singleton from halt onwards. This is an exact recursive marked construction, not an ordinary tower. Its last strongly connected component has size three or one, so the halt mark is intrinsic even under forgetting vertex names. Because the strongly connected components in a tournament have canonical total order, every automorphism fixes the chain and preserves the final component. Thus Aut(T_t) is C3 before halt and trivial afterwards. While running, H_t strictly extends, so tournament sizes need not be read to recognize a halt; they only store history. This is a theorem for externally constructed finite tournaments, not a simulation inside an ordinary finite-group tower.

It also certifies a sharp negative lesson: taking Aut *forgets* N completely, not merely its highest bits. The ordinary iterations from C3 are C3 → C2 → 1; from the trivial group they are already stationary. The history-carrying transitive tail is exactly what cannot be treated as preserved by a transition proof. This mirrors the relaxed Recamán construction hitting 852655 by freely choosing an addition: an external generator can reach exactly the right state while violating the required intrinsic rule.

## Variations worth separating

1. **Marked compiler with bounded slowdown (strong sufficient target).** Encode each configuration as a marked stage. For a fixed k, prove each block of at most k actual Aut steps realizes the next configuration, with a fresh running mark and no premature centerlessness. A halting configuration must become centerless. Running marks are the forward invariant, not just decorations on a few consecutive examples. Allowing a computable but not uniformly bounded slowdown would already suffice if transitions remain finite and nonhalting stages cannot become centerless.
2. **Clock-free reduction (equivalent to the original target).** Only demand the correct eventual centerlessness, never a literal time or configuration trace. This is weaker than the marked compiler and is compatible with using a halting certificate as a global graph obstruction. Search for this independently; an intrinsic compiler is sufficient, not necessary.
3. **Single observation vs eventual repetition.** Replacing centerlessness by abstract isomorphism between two iterates changes the target. A marked repeat needs to preserve all subsequent transition predicates; a reported scalar repeat does not supply that. In the exact centerless formulation, exhibiting a finite centerless stage is already a positive certificate. Demonstrating arbitrarily long finite timers or a single divergence example alone does not supply an effective halting reduction.

A concrete intermediate target is a two-branch gadget on a common running family: prove the *same* zero/nonzero test that determines which group chart is read also determines which chart is present in its full automorphism group, and prove closure of both outputs under the gadget. This is the analogue of carrying both the proposed Recamán landing and the occupied-address predicate. An externally computed branch, even if the chosen output has the desired order and signature, is the relaxed walk, not the conjecture.
