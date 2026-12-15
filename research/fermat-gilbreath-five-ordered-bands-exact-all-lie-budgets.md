# Five ordered bands cost exactly 3e+s+3 adaptive threshold reads

The [mod-192 288-gap guard](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md) reduces to five ordered bands with alternating pass/fail verdicts. For e arbitrary lies and s recognized erasures, the exact worst-case adaptive cost is **3e+s+3**, versus **4(2e+s+1)** fixed. The adaptive upper bound actually identifies the band, rather than just checking the alternating verdict. It does not locate the recipient gap within a passing band. Re-querying a physical label is allowed; if it is forbidden, one lie or one erasure is already impossible on this fixture.

## Lower bound from three adjacent bands

With three alternating candidates, answer in favor of the middle candidate until one extreme has spent e+1 discrepancies. If its cut was used e+1 times and the other cut x times, the center has e lies left and the other extreme has e−x left. They have opposite verdicts, and their single separating cut can sustain 2e−x additional shared replies (give exactly the answers that each hypothesis can treat as lies). At least 2e−x+1 more reads are required. Including the first e+1+x gives 3e+2. Constant reads only cost time.

For five bands the first informative cut has a side with at least three consecutive bands. Answer from that side: all three survive with their full lie budgets. Thus at least 3e+3. Front-loading s erasures adds s to the lower bound.

## Upper bound by querying the less-discrepant outer pair

Think of the five candidates as left pair / singleton center / right pair. Initially use only the two cuts bordering the center. The two members of each pair always have equal discrepancy counts until probing inside the pair. At each step use the cut at the outer pair that has the **smaller** count of past discrepancies (ties arbitrary).

An answer either increments this chosen pair's discrepancies alone, or increments both the opposite pair and the center. Thus each read increases exactly one outer count. Stop this stage when one outer pair reaches e+1 discrepancies. Write d≤e for the other outer count and c for the center count. The stage cost is e+1+d. Also c≥e−d: the eliminated pair had to advance from d+1 to e+1, and at every such step it had strictly more discrepancies than the other pair. The algorithm never selected its cut there, so each of those increments also charged the center.

If the center is already impossible, locate the surviving member of the outer pair with 2(e−d)+1 repeats of its inner cut. The total is at most 3e+2. Otherwise set a=e−d and b=e−c for the remaining outer pair and center. Use the cut separating that pair from the center. If the center receives a+1 confirming replies, the outer pair is impossible: the cost is at most a+b+1. If the pair receives b+1 confirming replies, the center is impossible. With u earlier center replies, any true member of the pair has at most a−u lies left. Resolve the pair with 2(a−u)+1 repeats of its inner cut. The total for this second stage is at most 2a+b+2. Including stage one gives
```
(e+1+d) + 2(e−d) + (e−c) + 2
= 4e+3−d−c <= 3e+3.
```
Re-ask erased queries and add s. No probabilistic or independent error model is used.

## Fixed reads and the freshness wall

For each of the four adjacent pass/fail pairs, exactly one of the four cut locations separates it. With a fixed bank each such cut needs 2e+s+1 copies: otherwise erase up to s of its differences and share the remaining responses with at most e errors on either side. Conversely these copies suffice by majority after erasures. This is exact for the original raw-label chart as well, because for each of the four boundaries we can choose two physically adjacent placements on its opposite sides, which have only one distinguishing raw offset.

If *every named physical offset may be used at most once on a branch*, take any consecutive pass/fail endpoints. There is only one physical label on which their honest tapes differ; one allowed lie or erasure can hide it. No adaptive tree can win in that stricter sense. This is separate from reading a fresh reply at a repeated place.

## Full fresh-retention curve, with arbitrary faults

The physical placement interval is [−264,280], with bad singleton placements −135 and 104. Put D=2e+s. Two placements have Hamming distance exactly their physical separation, so retain exactly the good placements farther than D from both bad points. Any retained good point any closer would allow a common transcript under fresh queries (erase s differences and split the remaining up to 2e), regardless of adaptivity. Write (v)_+=max(v,0). The maximum retained count is
```
(129−D)_+ + (238−2D)_+ + (176−D)_+.
```

- For D≤118 all three good intervals survive. They alternate with the two bad singletons, so the exact costs at maximum retention are 3e+s+3 adaptive and 4(D+1) fixed.
- For 119≤D≤128 only the two outer good intervals survive. Treat both bad points as one middle bad band on the promise (fresh reads need not distinguish them). The three-band cost is 3e+s+2 adaptive and 2(D+1) fixed by the same sequential certification and middle-transcript lower bound.
- For 129≤D≤175 only the rightmost good interval survives, giving D+1 reads fixed or adaptive. At D≥176 the retained set is empty and zero reads suffice.

For these upper bounds replace each repeated virtual cut by unused physical labels across that gap. There are at least D+1 of them, all with the same honest answer on the promised candidates. After D+1 physical queries on one cut, majority of the at least 2e+1 unerased answers gives the true value, so any further virtual query on that cut is answered without reading. This preserves the fault accounting. For each lower bound choose one representative of each promised alternating band, treating a query as a threshold on those representatives or as constant. The same bounds apply, and lower bounds on the fixed strategy count boundary regions, not literal sites, in the trimmed menu. This includes [Kaczynski's one-lie retention](https://github.com/eliottcassidy2000/math/blob/2820bf7202db04abd708090baabf8802caaddc4d/research/gilbreath-288-edge-toll-mod164-and-fresh-guard-frontier.md) and [Weil's small-D extension](https://github.com/eliottcassidy2000/math/blob/c922dd6fbbb4f604485e789610f49e3b52577e38/research/weil_gilbreath_mod192_multiple_lie_guard.md); the transitions at 119,129,176 arise from physical distances to the finite endpoints.

The conclusion is an exact finite observer budget, not a source of the assumed arithmetic envelope at a general prime gap.
