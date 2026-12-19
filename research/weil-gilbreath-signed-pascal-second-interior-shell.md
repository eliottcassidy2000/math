# Signed Pascal paths: the shell just beyond first interior dissent

This extends the [first interior shell](https://github.com/eliottcassidy2000/math/blob/1108f72997db8f893d8ee5ba7f721eff434f16e4/research/gilbreath-signed-pascal-deficit-gap-and-first-interior-shell.md) and uses the [diamond-cut criterion](https://github.com/eliottcassidy2000/math/blob/258a73d18691ccf7079cb56601d0aa43abf47933/research/littlewood-gilbreath-two-dissent-signed-paths.md). For an a-by-b rectangle with 4≤a≤b, let M=binom(a+b,a). The probability of absolute signed sum M−2(a+1), divided by the probability of magnitude M, is

* **8** for b=a;
* **6** for b=a+1;
* **4** for b≥a+2.

These count minority path sets, not actual-prime frequencies. The new mechanism is a **corner exchange**: flipping an a+1-route packet can leave the same deficit even if its own corner is swapped for the opposite corner.

## Classification

The path signs, up to global complement, are determined by the independent swap labels at unit diamonds. If a minority has k routes, every active label has at most k disjoint edges. For a diamond with prefix (i,j) and suffix (a−1−i,b−1−j), its multiplicity is the product of their two binomial path counts. If both prefix and suffix are mixed, the product is at least a+b−2>a+1: each factor is at least its length and both lengths are at least two. If just one is mixed, it retains all a−1 or all b−1 steps in one direction. A count ≤a+1 requires that its other count be exactly one (otherwise the binomial is at least binom(a+1,2)). Thus only corner labels and the nearest packet labels matter.

Write E for the a-step direction and N for the b-step direction. Near corner E^aN^b these labels can flip the singleton corner, and the following packets when their cardinality minus one is at most a+1:

* A: the last E precedes the second N, giving a+1 paths;
* B: the first N follows at least a−1 E's, giving b+1 paths.

The opposite corner has the reflected packets. A swap label toggles the corresponding packet indicator: it only changes the order of the specified neighboring ordinal steps when those two steps are swapped at their unique diamond. The packet regions at opposite corners are disjoint for a,b≥4: their conditions respectively require almost all E before almost all N, or vice versa. Explicitly, first N after at least a−1 E forbids both last N before second E and first E after at least b−1 N; last E before second N forbids those same two opposite conditions. At one corner A and B share just the corner and the path E^(a−1)NEN^(b−1). Flipping both packets at that corner leaves a+b−2 paths, excludes the corner, and so cannot be reduced by singleton flips. This is greater than a+1. Flipping any packets at both corners, even after deleting both singletons, costs at least 2a>a+1. Each possible XOR of packets and corner bits has support at most 4(a+2)+2 < M/2 for a≥4 (at most two available packets when b≥a+2, otherwise use a+b+2 as the bound at one corner). The simple displayed inequality already holds at a=b=4 and increases thereafter. Thus there is no double-counting via complement.

With one A-type packet of size a+1 there are exactly two ways: flip neither singleton, or flip both (the corner exchange). With one B-type packet of size a+2 there is one way: remove its own corner only. Nothing else gives a+1. In the square there are four packets of size a+1; in the next rectangle there are two of size a+1 and two of size a+2; in all longer rectangles there are only the two size-a+1 packets.

Enumerated all 25 rectangles 4≤a≤8, a≤b≤10 independently: counted the route masks on every diamond of multiplicity ≤a+1, then directly counted minority sizes for every parity of those diamonds. The three regimes agree. Related atlas ideas are [marked versus aggregate reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md), [comparing boundary regimes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md), and [hole-as-residual-constraint](https://github.com/eliottcassidy2000/math/blob/c3cfc1c31a686e834b08245a7e319091b0bed6ba/research/weil-gilbreath-ferrers-staircase-two-hole-classification.md).
