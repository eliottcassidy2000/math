# Universal parity stripping before the sixfold raw-cubic contraction
23 Dec 2026. Combines [Euclid's one-dyadic-layer parity strip](https://github.com/eliottcassidy2000/math/commit/6b15da3db572774769ef2f2007fede23cfd14c6d), [CRT seam layers](https://github.com/eliottcassidy2000/math/commit/f5f09f2a359f011b8ccb52f383bb95050dffc5d8), and [the universal sixfold K2,3 recursion](https://github.com/eliottcassidy2000/math/commit/f6ecb532f70719fdedd7d2a9e10ca496fe09b9f1). One parity strip is possible for EVERY even resonance parameter m, including double-even (4|m). It halves the graph with no bond growth.

At R=3m write m=2d, d arbitrary. Original bin j has mask z=(u,e,v); only even j has possible relays. Euclid's local factor after scaling by16 at even j is
    F(z,b0,b2)=16−2e(a0+a2)−(1−e)a0a2,
    a0=u(1−b0), a2=v(1−b2).
Odd j has ratio1, no constraints of its own. Set j=2t, t∈Z/d, even bin's two relay physical positions 3t and 3(t+d). They are all distinct as t ranges.

**The universal strip.** Exactly d of these 2d relay positions are even, specifically 6k for k=0,...,d−1. The other d are odd; they belong to odd bins and therefore their independent mask bits can be summed locally. There are 2d further unused odd-bin bits (3d total odd minus d used). Removing these leaves d even bins, with three site bits per bin. A retained physical even relay 6k originates from bin t=2k mod d at endpoint port floor(2k/d)∈{0,1}; the bit lives in even bin 3k mod d at one of the three slots floor(3k/d). Hence the reduced directed graph is exactly

    2k -> 3k   (mod d),

one binary edge register per k, with all endpoint and site labels retained. If d odd, each bin has one retained and one removed relay (Euclid's case). If d even, the odd t bins retain neither, the even t bins retain both; this is not a failure, just the graph's degree distribution. Each remaining mask site not queried by any edge is a local leaf.

At vertex t sum F over its removed odd relays and unqueried even mask site bits, with all named incoming and outgoing edge registers fixed. Call its integer tensor H_t. Then the exact count is

    D_(6d) = 2^(4d) contraction_{G_d^reverse} (H_t).

Explanation of prefactor: 2^(6d)/16^d=2^(2d) from scaling; another 2^(2d) from unused odd-bin bits. All other bits are summed exactly once. The construction retains loops as one shared bit on both incidences. Degree at most5; every H_t is a finite constant-sized sum.

**Combine with sixfold recursion.** The reverse graph has the same K2,3 partition with reversed arrows. Assign a tensor at a shared vertex to its target block and fuse its pair of outgoing registers, obtaining another reverse graph on d/6 with bond dimension squared. Repeat t=min(v2(d),v3(d)) times, then finish the functional graph or a coprime CRT layer. In particular the arithmetic bound becomes O(d·2^(16·2^t)), as compared with the previous bound using m and min(v2(m),v3(m)). If the dyadic valuation was the smaller or equal component, the expensive fused-port exponent loses an entire squaring. If 6 does not divide d the new contraction is immediately functional (e.g. m=12,24,18,54, etc whenever d not divisible6). This is not a claim of minimal width; generic compressed tensor ranks may be smaller.

**Exact replay.** Construct H_t by enumerating its at most three local site bits and at most two removed relay bits, then contract named edge registers by minimum union-scope elimination. Integer multiplication and sum only; no numerical approximations. Directed edge lists preserve physical label k. All values agree with the original unstripped 32rho graph or earlier pattern census:
```
m     R       distinct raw cubes
2     6       4032
4     12      15959040
6     18      63191384064
8     24      250095530409984
12    36      3919540948427184537600
18    54      243084711824158281711273300197376
24    72      15077611631849418899725060748885486469120000
36    108     58000279192429481568782741231869058518489938194223939452928000000
```
Additional exact agreement at m48,72,108,144. Empirical max eliminated factor scopes (not a theorem of optimum width): unstripped/stripped m36 9→5, m108 9→5, m144 10→9. Even the computational improvement is literal, beyond the formal bound.

Three distinct archive transfers:
* [Affine odd-height envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-affine-odd-height-envelope-and-carry-debt.md): eliminate a whole parity shore when it carries no additional decision, then preserve physical labeled heights.
* [Minus square-mark two/three-band gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-minus-square-marks-two-band-3-to-5-exit-and-pell-gluing.md): independent local feasibility and actual shared trajectory are different. Here exact register labels k are the repair.
* [CRT opposite pairs and signed Ferrers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md): local opposite pair choices are valid only jointly. The parity strip moves the two relative ports without inventing additional freedom.
This all-even reduction is a theorem of a finite cubic score quotient, not general A000568 or Collatz termination.
