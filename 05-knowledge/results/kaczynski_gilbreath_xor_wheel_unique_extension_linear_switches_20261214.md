# XOR wheel certificates: linear switches with one unique extension

[Euler's one-wheel lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/305c770a60fd2ce2cefc634f63105934944e003e) gives an exponential switch cost for a direct parity vacancy bonus. It has a genuine scope boundary: if one allows deterministic auxiliary bits and tests several primes, parity has a linear-size exact certificate. More precisely d input bits with parity bonus 1+[even] admit **2d−1 physical switches and 2d−1 varying primes**, with one physical switch per input or auxiliary bit. Each input has exactly one admissible extension and its singular-series weight, up to one global factor, is exactly its prescribed bonus. The invalid extended settings have zero weight. There is no claim of actual prime occurrence or that a single common translation works for all the accepted settings.

## A three-bit XOR gate needs just two unit-factor wheels with one copy per bit

For a gate z=x XOR y, use the following vacancy counts at two distinct primes:

    F₁ = [z=0] + [x=0,y=1] + [x=1,y=0],
    F₂ = [z=1] + [x=0,y=0] + [x=1,y=1].

On a valid triple both numbers are one. On an invalid triple they are (2,0) or (0,2). To see this, when x=y the opposite-input sum vanishes and the equal-input sum is one, so the product is one precisely at z=0. When x≠y the two sums exchange roles and it is one precisely at z=1.

In either wheel each variable is required at most once with each sign across its three bonus subcubes. By [pairing the opposing demands](https://github.com/eliottcassidy2000/math/commit/8fbf62ceecec9d13808ae80c6f306746d51d1563) use only one moved label per bit at that prime, pairing demands or using the covered sink for an unpaired endpoint. Thus the two wheels enforce the gate with local factor exactly one before the constant normalization. A **single** gate wheel with one copy per bit cannot do this even if the positive weights on valid triples are allowed to vary: every nonempty vacancy subcube must be contained in the parity support, hence is a singleton. There are four valid triples with two of each polarity per bit, requiring at least two copies of each bit at one wheel. This is a local optimality statement, not a lower bound on all multi-prime global constructions.

## Reuse each physical switch across every gate by CRT

For each gate prime prescribe its option destinations for each bit as above; inactive bits have both options at the covered sink. Use a progression-free bonus set with the sink at that prime, so midpoints of distinct paired endpoints are not bonus residues. Fix one physical midpoint box per bit. If its desired two destinations at a prime are s and t, impose M=0, B=(s+t)/2, A=(s−t)/2 at that prime in the usual box

    B, B+M, B+M+A or B+3M−A, B+3M, B+4M.

CRT imposes all destination pairs simultaneously. Choose large even lifts with 0<A<M and disjoint ordered boxes. The four fixed anchors at a target prime hit the prescribed midpoint, never a bonus residue. For each prime, fill all the other required fixed residues using additional fixed labels whose coordinates at all other target primes are their covered sinks. CRT again gives distinct even lifts, all outside the boxes. Every setting has the same first-difference row by the independent box identities, even when a bit appears in many gate tests. As in the original vacancy compiler, dilate all offsets by the product of the nontarget primes through the span. This leaves target wheels unchanged up to a unit relabeling, and all other singular-series factors are constant across settings. The number of fixed filler labels and the resulting span are not claimed to be small.

For d≥2 use a chain (or any full binary tree) of d−1 XOR gates, with d−1 gate-output bits. Each input determines every gate output uniquely. Use two primes per gate and one final prime with one permanent hole and one bonus hole missing iff the final output is zero. That bonus needs just one label on the final bit. The same physical label participates by CRT in its gate and in the output wheel. Thus there are d+(d−1) labels that move and 2(d−1)+1 varying primes, proving the claim. The d=1 case uses only the output read. Since every gate contributes vacancy product one on success, not merely a nonzero count, summing the full singular-series weight over auxiliary assignments gives exactly the desired original table.

The direct one-wheel lower bound is not contradicted: the acceptance relation now lives in an enlarged cube, and the product of many local wheel counts implements the gate checks before projecting away the unique certificate. The projected weights are exact arithmetic chart weights, not frequencies of consecutive primes.

## Two corollaries about the circuit interface

For an arbitrary acyclic Boolean circuit of fan-in at most two, use one gate prime per gate and one vacancy bonus per satisfying local input/output assignment. Use exact singleton predicates in those at most three involved symbols. There are at most four valid assignments per gate, so a symbol has at most four demands of either sign at any wheel. Give each logical symbol at most four physical copies globally; at each prime choose the needed endpoint pairings and send unused copies to its covered sink. The multi-prime CRT construction then reuses those same copies regardless of fan-out. Valid extensions have gate vacancy product one and are unique; invalid extensions have product zero. One additional wheel can attach a fixed two-valued output weight (with additional output copies only if required by that weight). This bounds the **number of moving labels**, not the full arithmetic input size after dilation.

For an acyclic XOR circuit the sharper two-prime gate above keeps just one copy per symbol. Extra prescribed parity checks can be enforced by simple pin wheels on selected output bits: a single bonus hole is vacant exactly at the required bit, and no hole otherwise. This gives exact indicators of binary linear constraints (with the stated auxiliary computation) and preserves the labelled rows. In the parity chain the local product and unique-extension claim were exhaustively replayed for all 254 input words at widths one through seven.
