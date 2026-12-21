# Finite two-anchor certificate at 2803, and exact lower-wheel endpoint obstructions

Extend [our bidirectional NFA proof at3001](https://github.com/eliottcassidy2000/math/blob/a915abe5e83aebbb50c4436a05e11d2369a21efd/research/gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md) and [Euler's narrower-window 2909 result](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md). The finite arithmetic fixture is the indexed mod4 ending word of the first 1,048,576 half-gaps from prime3 through16,290,089, with those two endpoint primes only.

## 1. Exact all-completion upper result

Use the same nondeterministic fold with suffix/prefix/suffix minimization and 512-output windows plus 256 right collar. At candidate sieve cutoff **2803**:
- 36,621 ambiguous prime ranks in 14,309 initial blocks; first ambiguity at rank536451;
- the 1,001 overlapping windows all coalesce by depth168, with no unresolved window;
- peak minimized width2359, largest graph41,800 vertices and48,640 edges;
- worst-width window [967811,968579] coalesces by143;
- the earliest reference independently becomes binary at row168, and the leading ones through256 are verified from its common fixed early prefix;
- the exact maximum of the candidate gap envelope is99 in half-gap units (so exact integer byte arithmetic suffices in the reference fold).

The common row168 is covered: the first checked window begins at rank536195, earlier than the first affected output at depth168; every following output window overlaps as required, with the last extending to the final named endpoint. No cap, internal anchor or supplied higher height bit is required. Use precisely the code of the 3001 note, changing setup to2803. This proves the entire finite million-gap leading wall for all increasing wheel completions of the supplied ending word. It does not establish coalescence at every prime range.

## 2. A sharp necessary lower cutoff for even the first wall entry

There is a useful exact opposing bound on how low the wheel can go, **in this two-anchor indexed-ending model**.

By the earliest/latest theorem the latest admissible sequence is itself a valid wheel completion. The first raw gap after the prime3 anchor is p_1−3, where p_1=L_1 can take its largest allowed value. Prepending the prime2 gap1, the first potentially bad wall value is |(p_1−3)−1|=p_1−4.

At wheel cutoff113, direct backward greedy transport gives L_1=55,837 (and L_2=55,843). Thus there is a compatible tape whose wall fails already at the first nontrivial step by taking value55,833. This is an explicit wheel completion (allowed to include composites), not an actual consecutive-prime counterexample. At cutoff127, L_1=5 and L_2=7; the first 2,054 following ranks are fully forced (first ambiguity rank2055). Therefore the exact minimum sieve-prime cutoff for **all completions to have their first wall comparison correct** is127. Below that, the 113 witness remains allowed in every weaker wheel. Above that, both first values are forced by the stronger candidate restriction. This is an exact necessary lower bound for any two-anchor all-completion proof of the whole finite wall.

The two-endpoint asymmetry is visible at other cutoffs:
```
P      latest first prime after3 (allowed)     earliest final half-gap
43     3425777                              1715090
73     1630049                               861260
89     1030853                               597756
97      871289                               523778
113      55837                               (not needed for lower bound)
127          5                               (first wall forced)
```
The first-entry obstruction is distinct from a final-spill obstruction; it cannot be eliminated by proving only the final apex is small.

## 3. Exact final-spill check from the opposite extremal

For the same indexed ending word, take the earliest completion through the penultimate rank, then force the last named prime16,290,089. At weak wheel cutoffs this creates a huge positive last half-gap. The generation is exact and the preceding prefix can be folded to its own binary row; the long final-gap descent is then an exact count of binary right-edge drivers, not a full quadratic fold.

On the 1,048,575-gap earlier prefix, propagate ordinary integer rows to its first binary reset R. At each step record the rightmost driver and fold the large appended gap against it. For r≥R, driver parity is the binary Pascal subset transform of the reverse top gap parity word at the final endpoint. Compute all these driver bits at once by the 20-stage XOR subset butterfly (row addresses 0,...,2^20−1). Let W be the exact number of ones from R through the last driver. If the incoming gap at R exceeds W, the final normalized apex is incoming−W; otherwise it is (W−incoming) mod2.

Verified examples:
| cutoff | earliest appended final half-gap | preceding binary row R | exact incoming at R | suffix ones W | final half-gap apex |
|---:|---:|---:|---:|---:|---:|
|43|1715090|88|1715027|524316|1190711|
|73|861260|101|861099|524312|336787|
|79|766020|113|765929|524306|241623|
|83|676604|118|676528|524303|152225|
|89|597756|113|597653|524306|73347|
|97|523778|118|523668|524303|1|

The earlier drivers were all paid by simple subtraction in these examples (incoming gap stayed above every driver before reset). In the final row the cutoff89 extremal remains far too high; its witness persists at all weaker cutoffs. Cutoff97's *earliest* extremal instead spends its entire surplus, but this is not a universal final-apex theorem at97. Indeed the latest first-prime witness still fails the leading wall. The latter is why the two-sided endpoint read is essential.

The pair of bounds bracket the finite all-completion problem:
  necessary cutoff >=127,
  sufficient cutoff <=2803.
The gap is a real arithmetic-combinatorial problem, not a claimed exact threshold. A weaker wheel permits bad completions, so a proof cannot simply lower the sieve and keep the same two-anchor ending data without strengthening its constraints. Conversely the successful upper cutoff proves that reconstructing every intermediate prime is unnecessary.

## 4. A more flexible causal target

For a finite ambiguity group beginning at raw index l, its discrepancy cannot influence the leading wall before depth l (up to the separate fixed gap from prime2), because each difference row extends causal reach by one. If exact local language coalescence is proved before that leading-wall arrival, then the wall is protected even if other faraway groups have not yet healed. The earlier dynamic merger rule already ensures that interacting groups are tested together; this observation allows group-dependent healing horizons rather than one simultaneous global cutoff depth. It may let a lower wheel certificate tolerate long-lived disturbances in its far-right region, provided the same exact causality and no premature independence assumption are used.

The finite wall depends on the provided ending word and indexed anchors. Neither this causal statement nor the explicit weak-wheel counterexamples supplies the unbounded prime-side recurrence, and none represents a counterexample on the actual consecutive prime tape.
