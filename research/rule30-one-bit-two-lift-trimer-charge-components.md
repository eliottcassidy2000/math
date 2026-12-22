# Rule 30 two-lift words have an exact one-bit component invariant

Take named cyclic binary words of length n, except the all-one degeneracy. Retain those whose Rule 30 inverse return does not merge its recurrent pair: every cyclic 1-run has length 0 or 2 modulo 3. This is [the existing run-residue test](https://github.com/eliottcassidy2000/math/blob/44f73e78dad40ce1939014953ce88e13924c29e9/research/gauss-rule30-raw-zero-first-period192-packed-necklace-frontier.md). Include all zero as a harmless isolated vertex. Join words at Hamming distance one. This finite edit graph is not the physical rare-pulse graph.

For a retained word w put s(w)=number of 1-runs of length 2 mod 3 and Q(w)=(number of 1s+s(w))/3. Every retained edge preserves Q and reverses the swap/split sign. The exact components are:
- one component at each Q=k<n/3;
- if n=3k, three components at Q=k, one for each trimer phase, of size 2^k−1 each.
For k<n/3 the size is 2^k·n/(n−2k)·binom(n−2k,k). In particular both the split and swap sets individually contain no one-bit edges.

## Proof

If a 1 is erased in a run r, the two remaining stretches sum to r−1. For r=0 mod3 the only legal residue pairs are (0,2),(2,0); for r=2 mod3 the only legal pair is (2,2). Allow stretch length zero as residue zero. Thus exactly one 1 is replaced by one additional counted run, so Q is constant and s changes parity. Conversely a legal move adding a 1 is the reverse of a legal erasure. The sign claim follows from the run-residue criterion.

There is a unique named circular parsing into monomers 0 and trimers 111 or 110: starting immediately after any zero, take triples of consecutive 1s from the next 1-run, then use a 110 trimer if the run ends with two additional 1s. A consumption of the closing zero merely makes it a trimer endpoint. All other zeros are monomers. This parses each zero as a tile endpoint, and starting after another zero therefore gives no ambiguity. There are k trimers and n−3k monomers. The usual rooted cyclic arrangement count is n/(n−2k) times the binomial coefficient, with two colors per trimer.

A trimer changes color by flipping its final bit. The one-bit move 111|0 ↔ 0|110 allows a monomer and trimer to exchange positions, with any desired colors obtained by toggling. If there is at least one monomer, gather all trimers into one block with adjacent swaps. Move a neighboring monomer across the block to translate the packed block by one site; repeat for any rotation. This connects arbitrary colored layouts on the named circle. If no monomer remains, existing zeros mark a single residue mod 3, and a one-bit flip between retained non-all-one words cannot change that residue: the two words have a common zero. The three offsets each give the k-cube with the all-111 color deleted, still connected.

Thus to change the trimer charge via literal one-bit moves requires visiting a merging word or the exceptional all-one word. A split capable of the successive noncollapsing behavior in [Shannon's classification](https://github.com/eliottcassidy2000/math/blob/e7e7e649100ebb2c91bbe8f58a4253e4fcc89144/research/shannon-rule30-two-lift-plastic-perrin-census-period-five-exception.md) cannot have a one-bit neighbor with the same behavior: any retained mixed neighbor swaps, and its doubled child has an isolated one and collapses next. This does not assert that an actual physical pulse changes a parent word in only one position.

Exhaustive graph check for all named words through length 18 agrees. At length 18 the component sizes by k=0,1,2,3,4,5 are 1,36,468,2640,6048,4032, followed by three 63-vertex full-packing components.
