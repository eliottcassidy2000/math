# Strict four-state gain from the automatic Collatz spanning-tree test

Continue [the general tree Subspace Theorem certificate](gauss-collatz-automatic-two-place-maximum-spanning-tree-subspace-test.md). This exact finite slice demonstrates strict gain over two-address tests, not just a formal refinement.

Use four reachable states, normalized initial state0, state1 absorbing and odd, every state with access to state1, and canonical order of first occurrence of states2,3. Every state has limiting odd frequency1 if output1 at state1, since the finite branching Markov chain is absorbed almost surely. Thus A(u)=u exactly. Enumerate 65 such transition tables; test state words at the first 70 addresses with matched words capped at 240. After the repeated-state-word height test, 210 nonconstant output masks (with 1 odd) are checked. A conservative all-odd-block test uses the Boolean substitution iterated120 times; only fixed Boolean profiles are retained in this slice. The elementary constant-block and two-place pair tests leave 69 masks. The full tree DP excludes another 19, leaving 50 in this limited window.

Explicit witness, using any of six tested output masks on this transition table:
```
T=[[0,2],[1,1],[3,2],[0,1]]
```
For output mask 2 (only state1 odd), take the following seven addresses and preceding whole odd-block lengths:
```
u:  4 12 24 8 0 48 16
a:  0  2  4 0 0  8  0
```
The actual tree edges (u,v,h) are (4,12,6),(24,8,12),(48,16,24),(0,48,4),(24,0,2),(4,24,1). All repeat lengths are exact state comparisons. Thus sum u=112, sum a=14, sum h=49. The certified score with λ0=.630929 is (112+49)λ0+14−112=3.579569>0. Every two-address test in the declared window passes, but the seven-address tree excludes this tape as a genuine nonperiodic positive integer source. This uses the p-adic Subspace Theorem with a fixed number of coordinates, no limiting growth in its dimension.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/4cff396af820b54c6fe2cf6e29e514b0e6f30c43/research/code/gauss-collatz-four-state-density-one-subspace-tree.js). The classification does not include all four-state machines, and the remaining 50 masks need not represent valid sources. The next step is the full phase-dependent four-state census and a variant in which fractional terminal runs supply additional 3-adic valuation.
