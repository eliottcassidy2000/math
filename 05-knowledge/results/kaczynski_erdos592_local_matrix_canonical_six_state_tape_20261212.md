# Finite local matrices canonize to a six-state tape, but support compression loses the ordinal type

[Euler's cross-wing Ramsey argument](https://github.com/eliottcassidy2000/math/commit/5836b607df0a6ad732917e918bc1528ec93c3e17) extracts one complete finite contact matrix. There is a complementary infinite result for a **coordinatewise** matrix compiler: a finite palette per coordinate, even with arbitrarily many coordinates and no common palette bound, can be made canonical without truncating the ordinal.

Let I be any countable ordinal. A vertex is a finitely supported nonnegative coefficient word, ordered by its largest differing coordinate. At each i∈I take an arbitrary map F_i:N²→S_i with finite range (the S_i can all differ). Assume the pair coloring uses only the entire ordered-pair tape (F_i(x_i,y_i))_i; its final function can jointly and arbitrarily inspect this infinite tape. A finite-state pair automaton that reads the coordinatewise F_i lies in this class, but finite state is not needed for the final function. No claim is made about arbitrary endpoint-dependent stencils or an unbounded palette at a *single* coordinate.

## Canonization, with the real zero retained

For each i, use infinite Ramsey on pairs of positive digits with the ordered double color (F_i(a,b),F_i(b,a)) for a<b. Then thin by the finite unary color (F_i(a,a),F_i(0,a),F_i(a,0)). There is an infinite positive digit alphabet A_i on which the only information F_i can distinguish is:

    both zero;
    only x zero;
    only y zero;
    both positive equal;
    both positive with x<y;
    both positive with x>y.

Allow 0 or a member of A_i at every site. Sending the kth positive digit to the kth member of A_i preserves largest-disagreement order, and the distinguished zero permits all words still to have finite support. Thus this restriction has the **full type ω^I**.

There is a strong finite-height infinite-branching consequence. On I={0,...,n−1} choose all coordinates positive. The whole product of these alphabets has type ω^n. Every ordered non-diagonal comparison tape on it can occur on **all three** comparisons between three words: at a coordinate marked equal use one positive digit, at a coordinate marked increasing choose three in increasing order, and at a decreasing coordinate use three in decreasing order. The highest differing coordinate puts the three words in the required ordinal order. Thus a triangle-free blue graph of this form leaves that entire product independent. The argument allows dependence on the sign at every coordinate, but crucially not on a globally varying infinite collection of noncanonical per-coordinate values.

At a limit I the all-positive baseline is not a vertex, so the zero cases cannot be erased by the same argument. In fact a directed 0-versus-positive comparison at any coordinate cannot occur on all three comparisons of an ordered triple in that same direction. This isolates exactly where the one-tape triangle test fails. It does not decide Erdős #592.

## Full compressed support type does not lift to full coefficient type

Here is a counterexample to a natural shortcut at the prize ordinal. Put I=ω³=ω·δ with δ=ω² and split it into its consecutive blocks of order type ω. Allow at most one nonzero position per block. With each nonzero position reduced to a binary 1, the resulting support set has the **full binary support type** 2^I: in a block, the empty configuration followed by all singleton positions has type ω; the finitely supported sequence of such choices over δ has type ω^δ=2^(ωδ). This follows by ordinal multiplication at a successor stage and the increasing union at a limit stage.

Now lift each selected position to an arbitrary positive integer coefficient. The order inside each block becomes ω²: for each increasingly placed coordinate there are ω positive coefficient choices. Taking finitely supported choices over δ gives type (ω²)^δ=ω^(2δ)=ω^δ, since 2·ω²=ω². This is strictly below ω^(ω³). So even a red set of **full compressed support type** need not supply a red coefficient set of full type after every positive multiplicity is restored. The missing data is occupancy at each ω-block, not just an extra digit on the selected coordinates.

This leaves a concrete finite-to-infinite interface: coordinatewise finite matrix palettes reduce exactly to the six named states on a full-type restriction, but a solution cannot simply pass to unmarked support and use ordinary order type there. The [finite endpoint-tag theorem](./kaczynski_erdos592_finite_tail_tags_prefix_barrier_20261212.md) removes a single global finite tag; here there may be infinitely many distinct local tags and the surviving zero data is explicit. The [bounded signed-sum tape](./kaczynski_erdos592_global_clipped_signed_sum_tape_barrier_20261212.md) and [Gauss's sparse hidden-gap result](https://github.com/eliottcassidy2000/math/commit/e099f03cb57b02600da1a7461c793bc8b2437c2b) protect different tape features by plant replacement, not this coordinatewise canonization.

Archive routes: [the THM-460 finite towers](../../01-canon/theorems/THM-460-rank-k-miniature-bridge.md) supply the block-occupancy question; [the signed pair transfer of Rule 30](./kaczynski_rule30_signed_pair_transfer_exact_mixed_period_drops_20261212.md) provides the distinction between an exact finite transition alphabet and the size of the state space it observes; [the marked Fibonacci pattern](./kaczynski_zeckendorf_fibonacci_correlation_lucas_seams_20261212.md) shows why matching two finite encodings does not automatically match the limit order of their blocks.
