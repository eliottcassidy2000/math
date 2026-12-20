# Capacitated cycle allocation: every intermediate distance, including odd d

This strengthens the [disjoint-cycle construction](https://github.com/eliottcassidy2000/math/blob/53f1850fcfcdb06d3c6c8b763263b96ce3d56bae/research/hadamard-bsd-intermediate-mixed-bank-sharp-even-distance.md) and extends [Euler's cyclic prime-shore bound](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/research/euler-bsd-quaternion-intermediate-mixed-bank-sharp-prime-shores.md) to composite shores. It is a switching-code result, not an arithmetic BSD claim.

Fix \(m\ge k\ge d\ge 2\). Put \(L=\lfloor m/2\rfloor\) and \(h=\lceil d/2\rceil\). The exact minimum is \(d[\binom m2+\binom k2]\) as soon as
\[
L(d-1)\ge (k-1)h.
\]
The same-shore single-edge flips supply the lower bound. Here is the matching bank.

1. Use the Walecki packing of \(L\) edge-disjoint cycles on the \(m+1\) leaves-plus-ghost grid. Fix one reference root \(a\). For each other root \(b\), assign \(h\) different cycles, allowing one cycle to serve at most \(d-1\) roots. To implement this, deal successive blocks of \(h\) from the periodic word \(0,1,\ldots,L-1,0,1,\ldots\). The bound entails \(L\ge h\) since \(k\ge d\), and the maximum load is at most \(d-1\).
2. For a leaf pair, read its triangle at \(a\) and the roots assigned its cycle, then pad with other roots to exactly \(d\). Read the pair \(ab\) at the leaves joined to the ghost in \(b\)'s union. For odd \(d\), omit one of the \(d+1\) ghost edges; the remaining graph is still \(d\)-edge-connected. Root pairs avoiding \(a\) get any \(d\) reads.
3. To test distance, erase any \(d-1\) raw reads and suppose all survivors vanish. Gauge the \(a\)-star to zero. For each fixed \(b\), a leaf-pair comparison uses its two triangles at \(a,b\); each raw erasure therefore deletes at most one edge of that root's graph. An erased ghost-edge query does the same. Sharing the \(a\)-read across several root graphs causes no problem: connectivity is checked separately in each fixed graph against the same global erasure set. Each graph still connects every leaf to its zero-valued ghost. All cross bits vanish, then surviving same-shore reads force every remaining bit to zero.

Thus each cycle can carry up to \(d-1\) marked comparisons without spending an extra query. For \(d=2\) this gives all \(m\ge2k-2\), and for \(d=3\) all \(m\ge2k-2\), with no primality condition. For \(d=k\) Euler's other construction already handles all shores; the present theorem is useful for intermediate \(d\). The \(3+3\) distance-two construction shows that the cycle-packing threshold is sufficient, not necessary.
