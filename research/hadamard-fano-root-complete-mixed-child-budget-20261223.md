# Complete child-sensitive budgets for mixed Fano repair faults

23 Dec 2026. Completes the mutable-read refinement of the [mixed lie/erasure theorem](https://github.com/eliottcassidy2000/math/commit/401fe96ef917a2254108a1fbad611a242a0d6db9).

At the optimal total-depth budgets for recovering only the eight Fano root stars, the exact minimum worst-case child-sensitive reads for (lies,erasures) (1,1),(1,2),(1,3),(2,1) are respectively **4,4,5,6**. Their total depths are 7,9,10,11, respectively. Thus the exact two-resource table is now complete (Euler's erasure-only ladder, the prior pure-lie ladder, and these four mixed cases). The third announced erasure after one lie adds one fine read, whereas the second erasure increases total reads by two but adds no fine read. This is quantified non-additivity, not a generic scheduling statement.

The decision recurrence and state are those in the mixed theorem; test budgets (1,3,h=10,k=4) impossible, k=5 possible; (2,1,h=11,k=5) impossible, k=6 possible. Native independent replay with the remaining-distance pair veto gave:
```
{"t":1,"e":3,"h0":10,"k0":4,"w":false,"nodes":2585505}
{"t":1,"e":3,"h0":10,"k0":5,"w":true,"nodes":996179}
{"t":2,"e":1,"h0":11,"k0":4,"w":false,"nodes":4201894}
{"t":2,"e":1,"h0":11,"k0":5,"w":false,"nodes":5171352}
{"t":2,"e":1,"h0":11,"k0":6,"w":true,"nodes":4536}
```
The exact Python replay in the linked theorem can be extended by:
```python
assert not prove(1,3,10,4) and prove(1,3,10,5)
assert not prove(2,1,11,5) and prove(2,1,11,6)
```
To accelerate it, use the pair veto described there: if surviving x,y from distinct stars have spent i,j lies, remaining unused stable differences d_s and mutable differences d_m, reject whenever min(h,d_s+min(k,d_m))<=2t-i-j+z. This is safe via the online balancing adversary: erase distinguishing reads until the remaining erasure budget z is exhausted, then charge either candidate's remaining lie budget, answering agreeing reads truthfully. All later choices remain adaptive and no read is repeated. The inequality is sufficient for indistinguishability on every possible continuation, not an assumed Hamming-ball approximation.
