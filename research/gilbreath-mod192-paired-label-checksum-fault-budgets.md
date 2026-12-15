# Paired-label checksums for ordered guards

Model: the recipient of one spare unit is on a line, and a guard is any binary function of that recipient. A physical named-label comparison gives a threshold bit, normalized by the known reference label and donor side. A *paired check* returns one bit, the XOR of at most two threshold bits; a lie or erasure corrupts that returned bit. Thus the price is one pooled report, not one physical label acquisition. Repetition of pooled checks is allowed. [Fixture and reduction to named-label cuts](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md).

## Fixed budgets at every fault level

For a guard with k actual changes of truth along the line, the shortest fixed bank against e lies and s erasures has
`ceil(k/2)*(2e+s+1)` binary reports, and needs no cuts except the guard boundaries. Write D=2e+s+1. Each opposite-status pair needs response strings at distance at least D: with fewer differences the adversary can erase up to s and split the rest between the two lie budgets. Conversely the distance bound suffices.

At each changing boundary the adjacent opposite-status placements require D probes incident to that cut. If k is odd, the two extreme placements also have opposite status, so at least D single-threshold probes are required: a pair of actual thresholds has the same XOR at both extremes. Introduce an exterior dummy vertex for the unused end of a singleton and sum the degree requirements, giving at least ceil(k/2)D pairs. For the upper bound, match the k changing boundaries arbitrarily (including the dummy exactly when k is odd). Opposite statuses mean the intervening cut set contains an odd number of matched real vertices; at least one matching edge crosses it. Repeat each matching edge D times. In particular, an optimal bank need not locate the placement within a constant-status band.

## Actual mod-192 fixture: four adaptive pooled reports for one lie

In order denote the five compressed bands 0,1,2,3,4. Reject precisely bands 1 and 3. The four changing boundaries are the cuts at -136,-135,+103,+104. In the tree below any numerical set means ask "is the band in this interval?", representable by a paired checksum (or a singleton at an exterior boundary). The two entries after it are the yes, no branches respectively. P=pass, R=reject.

```
[{1,2},
  [{2,3}, [{2}, P, [{2}, P,R]], [{1}, R, [{1}, R,P]]],
  [{2,3}, [{3}, R, [{3}, R,P]], [{1,2,3}, [{1,2,3}, R,P], P]]]
```

The five truthful answers, propagated along the tree with every zero- or one-bit flip, reach only their correct leaves. Equivalently keep disjoint state masks S0,S1 for placements with 0 or 1 disagreements. At reply a with compatible set M, update to (S0 intersect M, (S1 intersect M) union (S0 minus M)). This directly verifies every leaf. Three probes are impossible: the first interval is never exactly the rejected bands or their complement, so opposite placements agree on its truthful answer. One future lie still allowed for each, and two queries cannot separate them (give the first placement's answer and then the second placement's answer along that branch). Fixed paired cost is six, versus twelve fixed single-label reports, and versus six adaptive single-label reports in the source fixture. The four-cut global checksum is a different oracle: it costs three reports under one lie. These results classify the synthetic mod-192 chart, not the actual prime-gap cap.
