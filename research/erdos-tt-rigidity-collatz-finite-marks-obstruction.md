# The TT rigidity analogy distinguishes two Collatz clocks

**PROVED** for the indicated marked graphs. This is not a reduction of Collatz to a group automorphism tower, and it proves no positive-integer descent.

[Kjos-Hanssen's truth-table rigidity note](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md) reports a proof for the order of truth-table degrees. Its masked columns and generic translated rows recover enough stable reads that an abstract order automorphism cannot move a degree. The transferable idea is to prove that the proposed reads actually separate states before trying to transfer rigidity. The Borel lifting argument itself does not apply to the Collatz transition graph.

## Acceleration makes any finite local marking insufficient

On the positive odd integers let T(x)=(3x+1)/2^a with a=v₂(3x+1). The vertices of indegree zero are exactly the multiples of three. Every other vertex y has infinitely many of those leaves feeding into it:
```
x=(2^a y−1)/3,     2^a y≡1 mod 9.
```
Indeed 2 generates the six units modulo nine, so one congruence class of positive exponents modulo six gives precisely those leaves. On the graph with **any finite edge and vertex label alphabets**, two leaves feeding the same y must have both the same vertex label and the same outgoing-edge label. Their transposition fixes every other vertex and preserves the labelled graph. Thus no such local marking can make the accelerated graph rigid, even if its labels depend on the entire integers. This also rules out a faithful transfer to a rigid presentation if it asks that these finite-mark automorphism groups be preserved, as opposed to merely preserving orbits.

More precisely, forgetting marks altogether, restriction to Y={y:3∤y} gives a split surjection from Aut(T) to Aut(T|Y). Its kernel is the direct product of the permutations of each countably infinite leaf fiber. Number each fiber in increasing exponent order; extending a core automorphism by matching those indices gives the splitting. Thus the unmarked presentation has this large automorphism subgroup regardless of whether any positive orbit is nonconvergent. This is complementary to the [finite-group backward-fiber obstruction](collatz-automorphism-tower-finite-fiber-obstruction.md).

## Keeping time restores separation, not descent

With the full outgoing valuation a as mark, equal n-step mark words imply 2^(a₀+⋯+aₙ₋₁) divides the difference of the starting vertices: along a common word their difference is multiplied by 3^n / 2^(a₀+⋯+aₙ₋₁). Hence infinite words separate all positive odd starts, and every automorphism of this marked graph is trivial. The same proof with the one-bit parity mark on the **unaccelerated shortcut** works: use (3x+1)/2 on odd vertices and x/2 on even vertices, so n equal parity marks force congruence modulo 2^n. This finite-read statement is the elementary part of the classical [Bernstein–Lagarias parity conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13). The binary alphabet suffices before compressing the halving vertices, not afterwards.

A rigid marked graph can still have a nontrivial dynamic loop. The same valuation separation on signed odd integers leaves the marked directed two-cycle −5→−7→−5. Therefore even a proved rigidity statement, without a well-founded descent or a genuine orbit-preserving transfer, cannot exclude cycles. The TT result suggests how to design faithful reads; the missing Collatz step is still showing positive trajectories cross a descent boundary, or producing a map that actually carries those trajectories and that boundary to a tower theorem.

The separate [masked-drift result](euler-truth-table-rigidity-collatz-masked-drift.md) varies signs of the drift even at a fixed truth-table degree. Here the obstruction instead comes from forgetting the lengths of the halving paths.
