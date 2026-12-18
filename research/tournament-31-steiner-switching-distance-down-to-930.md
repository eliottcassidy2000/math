# The 31-label Steiner bank is optimal down to 930 triangle reports

The [23-sheet cyclic packing](./tournament-triangle-sharp-n-vs-3q-bound-and-31-bank.md) supplied by Hadamard keeps switching distance exactly **29−q after omitting its first q sheets**, for every q from 0 through 23. It was previously certified through q=10 by a uniform criterion, so this supplies thirteen additional optimal distances. At q=23 the target is distance **6** with **930** distinct reports. The [separate eleven-sheet packing](./tournament-31-eleven-cyclic-steiner-omission-banks.md), which retains all six of Littlewood's power systems, also reaches exact distance **18** with **2,790** reads at its last prefix. These two ordered packings are not identified.

A single-edge switching difference proves optimality in the entire distinct fixed-triangle model: every one of 465 edges must be in at least d surviving reports. Each triangle counts for three edges, so a bank needs at least 155d; the packings attain that number. Distance six protects against twice the number of wrong reports plus flagged erasures being at most five.

## Certificate for these specific designs

Suppose fewer than d retained triangle reports are nonzero. Any representative of the nonzero switching state has support size r>d. Indeed incidences through r support edges initially give rd, and correcting for overlap subtracts at most 2 binom(r,2), since a pair of edges meets in at most one triangle. For 1≤r≤d the resulting lower bound r(d−r+1) is at least d.

Pick a physical anchor. Switch to zero every edge at that anchor. Its representative support consists only of the omitted link plus the retained nonzero triangles at that anchor, one possible edge per such triangle. In the replay the anchor is translated to zero. A clean vertex is one incident to no active retained report. Rows through known clean vertices can force out a candidate edge immediately if it is their only remaining candidate. Two additional deductions avoid enumerating the support:

* A retained row with exactly one candidate edge is a private read of that edge. The cheapest d+1 edges by private-read counts (including a forced active exceptional edge if present) already yield a lower bound; if it is at least d, the branch is impossible.
* For a candidate edge e, a row through e is usable when every other candidate edge in it has a private read. XOR the original row and one private read of each of those other edges to obtain e. These witnesses are disjoint across the usable rows through a fixed e: the other edges in different rows are distinct, their private reads cannot be shared and cannot contain e. Thus d usable rows force e out of the purported support.

Ordinary incidence counting supplies the needed clean anchors. At q≤18, some vertex sees at most one active triangle, so the replay tests every possible exceptional active row for the anchor. At q≥19 it checks clean pairs, triples or quadruples. At q=23 at least 16 vertices must be clean; a small ordered hypergraph search excludes every such set. In particular the certificate tracks *named rows*, not just their degrees. There is no implication that an arbitrary bank with the same omission degrees has the same distance.

## The next cyclic packing target is 24, not 25

There are 130 admissible cyclic triangle orbits, grouped into 65 undirected distance signatures of multiplicity two. An admissible orbit has three distinct undirected distances. The 64 possible signature types of a cyclic Steiner sheet are the exact covers of the fifteen distance labels by five such signatures. Multipliers act transitively on the distance labels, so each label occurs in 130·3/15=26 admissible orbits. Any 25-sheet packing would leave five admissible orbits, one at each distance; they give a 26th sheet automatically. The exact cover replay excludes a 26-sheet packing in 5,075 nodes. Thus at most 24 cyclic sheets exist. This upper bound applies only to cyclic systems in the common translation chart; it does not exclude noncyclic packings.

[Standalone replay](tournament-31-steiner-distance-930-two-bank-replay.js) runs both distance certificates and the packing upper bound. The result concerns labeled triangle parities of edge flips modulo cuts, not unmarked Hamilton-path coverage or arithmetic Frobenius.

## Subsequent packing closure

Kaczynski’s [exact 24-sheet exclusion](https://github.com/eliottcassidy2000/math/blob/5a94e21c4e4f576eae1182dc732c6f45ef2143be/research/tournament-31-cyclic-steiner-maximum-23.md) closes the remaining case: **23 is the maximum in the common cyclic chart**. His [pin census](https://github.com/eliottcassidy2000/math/blob/6d18aa411ea244301f8dd126257fa5ea082e810c/research/tournament-31-cyclic-steiner-maxima-census-and-power-pins.md) also shows **11 is maximal with all six power sheets held fixed**. These packing bounds do not rule out a noncyclic triangle bank at distance five.
