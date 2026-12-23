# THM-289: Generalized Reversal Cancellation Theorem

**Status:** PROVED for nonempty packings. Degree corollary repaired 2026-12-23.
**Filed by:** opus-2026-04-04-S3
**Depends on:** OCF, THM-287, THM-288

## Statement

For any nonempty independent set I = {C₁,...,C_k} of vertex-disjoint directed odd cycles, where
every cycle uses ONLY tile arcs (zero base-path arcs), the total contribution to any
multilinear coefficient at the top combined degree is zero:

  Σ_{all 2^k orientation combinations} Π_{i=1}^{k} (-1)^{f_i} = 0

where f_i = number of forward tile arcs in cycle C_i, and the sum ranges over
all assignments of each cycle to its original or reversed orientation.

## Proof

Each cycle C_i has length L_i (odd). The reversal C_i^rev has f_i^rev = L_i - f_i
forward arcs. Since L_i is odd:

  (-1)^{f_i} + (-1)^{L_i - f_i} = (-1)^{f_i} (1 + (-1)^{L_i}) = (-1)^{f_i} · 0 = 0

For the full independent set with k cycles, the 2^k orientation combinations form
a product:

  Σ_{ε₁,...,εₖ ∈ {0,1}} Π_{i=1}^{k} (-1)^{ε_i(L_i-2f_i)+f_i}
  = Π_{i=1}^{k} [(-1)^{f_i} + (-1)^{L_i-f_i}]
  = Π_{i=1}^{k} 0 = 0

since the sum factorizes over the independent cycles (vertex-disjoint ⟹ tile-disjoint). ∎

## Consequence: The Degree Cap

**Corollary (Degree Cap Theorem, corrected).** On the fixed Hamiltonian
spine the maximum degree for n at least four is 2⌊(n−1)/2⌋. Orders one
and two have degree zero and order three has degree one.

**Proof.** Each Hamilton order uses at most n−1 tiles. When n is even
the terms of degree n−1 cancel in pairs by reversing the spanning path.
When n is odd and at least five, use the spanning chord path of
[THM-288](THM-288-max-degree-from-hamiltonian-cycles.md). At even n at
least six take that path on the first n−1 labels, leaving an isolate.
Both directions have the same sign and the possible attachments at the
two ends contribute twice in total, by reversal. At n=4 take 2,0,3
with 1 isolated. See [the full argument](../../research/chan-pak-rule90-spine-faces.md).

**RETRACTED** from the original proof and its Layer 2 discussion is the
inference that all contributing cycles must use a base-path arc.
The reversal identity cancels only the top combined degree. Lower terms
can omit a closing tile, already on 0,2,4,1,3 at order five. The
earlier unsupported percentages by cause of zero are withdrawn.

## The Error That Revealed the Structure

Initial analysis incorrectly included 6-cycles (EVEN length) in the OCF decomposition.
The OCF H = I(Ω, 2) involves only DIRECTED ODD CYCLES. Even-length cycles don't appear.
Once this error was corrected, the degree-5 cancellation at n=6 can be seen directly
by reversing the orders as above. Reversal also handles each leading
all-tile odd-cycle factor in a packing.

## See Also
- THM-288 (max-degree from Hamiltonian cycles, odd n)
- THM-287 (quadratic OCF decomposition)
- THM-260 (Walsh degree bound — now EXPLAINED by this theorem)
- Scripts: h_ie_even_n_cancel.py, h_ie_deep.py
