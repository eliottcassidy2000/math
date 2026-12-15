# All start phases in one Gilbreath residue transfer

The [exact phase automaton](https://github.com/eliottcassidy2000/math/blob/8ff12b0277b70ef6aa012bfc2fbd58ebdb704a09/research/gilbreath-periodic-residue-ceilings-polynomial-phase-automaton.md) tests a mixed \(q\)-period of strict signs in the flat nonzero residue model, for odd prime \(q\). Normalize the first-fold residue and rotate so the phase-zero displacement vanishes. With period sum \(C\ne0\), at phase \(j\) the residue at time \(j+kq\) is \(r_j+kCj\). The automaton moves \((r,v)\mapsto(r+v,v\pm1)\) and matches \((x,v)\) to \((x,v+C)\) after \(q\) steps.

The earlier exact search runs one Boolean transfer for each start \(s\in[0,q-1]\). Instead use a \(q\)-bit **set of permitted window starts** on each state. For \(j\ne0\) and a proposed state residue \(r\), calculate its unique zero time
\[
z=j+q(-r/(Cj)\bmod q),\qquad 0\le z<q^2.
\]
For a window of \(t\) input residues, remove start bits from \([z-t+1,z]\cap[0,q-1]\), and likewise for \(z+q^2\) in case the window crosses the period boundary. Phase zero has no restriction for \(x\ne0\). If \(x=0\), zeros recur every \(q\) and such a stream cannot maximize: a normalized stream with \(x\ne0\) has only \(q-1\) zeros across \(q^2\) positions, hence a zero-free run of at least \(q\) inputs.

On each transition AND its incoming set with the new residue mask; OR sets from multiple predecessors. Induction gives the exact set of starts for which at least one path leads to each state. In particular, OR never allows a prefix at one start to combine with a suffix at a different start. Test the endpoint's set for nonemptiness. To recover one witness, choose a surviving start bit and rerun the Boolean transfer with predecessors. Direct signed recurrence checks the recovered path's window.

For \(w\)-bit words this uses \(O(q^6\lceil q/w\rceil\log q)\) word operations for binary search, improving the unbatched \(O(q^7\log q)\). The transfer's working memory is \(O(q^2\lceil q/w\rceil)\), with \(O(q^3)\) extra for the final witness. The [JavaScript replay](gilbreath-periodic-phase-parallel-starts-replay.js) packs two 32-bit words, matches all earlier results through 41, and gives:

| \(q\) | Zero-free input residues | First-fold signs | Starting phase | Initial \((x,v)\) | Drift \(C\) |
|---:|---:|---:|---:|---:|---:|
|43|1100|1098|19|(41,15)|21|
|47|1258|1256|18|(31,32)|1|
|53|1652|1650|5|(17,8)|5|
|59|1883|1881|42|(2,34)|5|
|61|2005|2003|36|(59,36)|5|

The structural counterpart of the [bounded integer lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) is retaining a set of viable window labels on each residue path, rather than treating survival at any one phase as enough to certify the whole window. These are exact residue ceilings within the stated periodic-sign class, not actual consecutive-prime realizations.
