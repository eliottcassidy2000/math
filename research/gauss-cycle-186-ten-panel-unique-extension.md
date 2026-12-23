# The ten-chart rung and unique extension to exceptional eleven-panels
Cycle 201/223, manifest 000186 (decoding complexity; title only). Independent finite geometry.

Exact Schur search from pass194, target10, enumerating instead of early return: 394354 states, 6001615 checked divisions, 62064 PSD panels containing plane0. Total 62064·35/10=217224. Transvection BFS yields 50 GL₄(F₂) orbits, size spectrum (size:number) 168:3,560:3,840:2,1680:10,2520:2,3360:3,5040:18,10080:9. Reflection/simple-root routine from pass200 gives the following complete counts:
| lattice | orbits | labeled panels | extend to 11 |
|---|---:|---:|---:|
|E8|10|57120|16800|
|E7|15|102480|82320|
|E6|17|44968|8960|
|D6|2|3360|0|
|A6|2|3360|3360|
|E6+A1|1|5040|5040|
|D5|2|336|0|
|A5+A1|1|560|560|

For each of the 50 reps, test each of its 25 missing planes by exact positive-semidefinite Schur elimination. **Every ten-panel extends to at most one eleven-panel.** Exactly 117040 extend, agreeing with 10640·11. The extension transitions, counted by labeled ten-panels, are E8→E8 16800; E7→E8 1680; E7→E7 80640; E6→E7 8400; A6→E7 3360; E6→E6+A1 560; E6+A1→E6+A1 5040; A5+A1→E6+A1 560. The root type is recovered using the connected components and arm lengths of the simple root graph, no external root-lattice labels assigned by determinant alone.

The 11-panel family is consequently a packing of 10-subsets: no two distinct optimal panels share ten or more charts. It is not a complete Steiner design on all 10-subsets, or even all PSD ones: 100184 PSD ten-panels cannot extend. This proves a sharp local uniqueness/selection theorem, complementary to the 3-delete 5-insert flag exchange.

Replay: pass194 target10 collect all solutions; pass195 12 generator BFS; pass200 integer reflection closure; append each absent plane to each representative and test PSD by Bareiss with zero-row skips. Use the pass195 orbit lookup to assign the extension root type. All computations executed in exact integer arithmetic; no optimum claimed for other finite fields.

Archive: doubled-prefix unique one-test extension 105f1f32399ca97491d9d0a6f7d5eda0c59d6221; positive root lattice after predecessor path deletion 4c022a9aec20694df255b137d551fe8990411899; ternary residue Steiner systems d6f0b8d8026e15b64d0ca0f16a20c909b7943b68. Peer connection: marked-local one-step completion can be deterministic on its domain without covering all inputs, exactly like the peer's distinguishable receipt and transition condition.
