# Crypto-notes traversal 000069 — exact binary valuation law for two-flank spike cooling

Session 136. [000069](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000069-lpn-from-worst-case-decoding) title only. Independent integer cellular automata.

## Full theorem, every integer height A>=2

Infinite nonnegative tape with a spike A at 0, unit neighbors at ±1, zero elsewhere. D is adjacent absolute difference. The outer rays first cool to one at row A−1. Let a=2^v2(A) be the lowest nonzero binary place of A, t=A−1. Then:
- If a=1 or2, the entire tape is binary at t.
- If a>=4, the only nonbinary entries at row t are **exactly twos**, in disjoint intervals [-s-a+2,-s-1], one for every subset-sum s of the higher nonzero binary places of A. All other entries are 0 or1, and these 2-intervals each have bounding ones.
- Thus number of remaining high cells is (a−2)2^(popcount(A)−1) when a>=4, otherwise zero.
- **First binary row is A−1 + 1[4 divides A].**

This generalizes [068](https://github.com/eliottcassidy2000/math/commit/0e22a49e65551d4eed204617612db5ed0741a651), which established the powers-of-two plateau. It provides an exact valuation-controlled interior lag and a literal staircase union of translated dyadic blocks, not just a numerical delay.

### Proof

Outer payment traces are all ones, since the binary exterior begins with one 1 at the spike's adjacent position followed by zeros; the Pascal coefficient of the nearest position is always one. Thus outer rays reach1 exactly at A−1, and no earlier full binary row can exist.

For heights A=2,3 direct replay gives fully binary at row A−1. If A=2^k>=4 the 068 theorem gives row A−1 equal to 1, a−2 copies of 2, 1 inside the causal cone. At the next step it is binary: no difference involving a 2 exceeds1 (each adjacent cell 1 or2). Outside the cone was already binary.

For A not a power of two, let q be its largest binary place and H=A−q, 1<=H<q. Handle q=2 by A=3 already. By the exact dyadic plateau of 068 at row q−1, followed by one difference, row q consists precisely of two spikes H at -q and 0, each with immediate unit neighbors and otherwise zero. This is exact for q>=4, including H=1, since the exterior binary Rule90 at dyadic q has unit nearest outside neighbors as proved in 068.

There are r=H−1<=q−2 further steps to row A−1. The two causal cones from the spikes are **disjoint and separated**: [-q-r,-q] and [-r,0]. Every window inside each cone sees exactly the corresponding isolated spike and its adjacent unit neighbors, with no other spike or its adjacent unit neighbor (because r<=q−2). Thus row A−1 inside these cones is precisely two translated copies of the row H−1 for the isolated H-spike. Outside both cones all inputs were binary, hence the resulting cells are binary. For H=1 the whole row already binary. Otherwise induction on H applies. Removing the leading place of A preserves its lowest place a and strips precisely the highest choice in the subset-sum address; copying with shifts -q and0 restores all possible subset sums of higher places. That proves the interval law, with unit cells on both boundaries of each high block inherited from the smaller copies.

Every remaining high value is2 with adjacent values1 or2. The following row is therefore binary throughout. This proves the exact first cooling time, including the modular-four distinction.

## Exact checks

Replayed all integer A=2..512, checking not just the high count but exact position set against the subset-sum formula above, every claimed high value equals2, and next row entirely binary. Zero discrepancies.

- A=4, a=4, blocks=1, high count=2.
- A=12, a=4, blocks=2, high count=4.
- A=28, a=4, blocks=4, high count=8.
- A=60, a=4, blocks=8, high count=16.
- A=124, a=4, blocks=16, high count=32.
- A=256, a=256, blocks=1, high count=254.
- A=508, a=4, blocks=64, high count=128.
- A=512, a=512, blocks=1, high count=510.

A=508, for instance, has six higher binary places above a=4, giving 64 disjoint two-cell high blocks at its first boundary cooling. A=512 has one block of510 twos. These dramatically different interior geometries have identical delay one. This is a concrete example where a single scalar time or amplitude fails to reconstruct the named defect pattern.

## Three distant mechanisms

- [Exact dyadic dilation of Gilbreath first hits](https://github.com/eliottcassidy2000/math/commit/cafb2fc20454d51293edcc8c36d34b6a404813b1): this is a different doubling identity (height digit rather than time repetition) but the same power-of-two exactness isolates the address blocks.
- [Zero-regiment classical boundary and first-hit handoff](https://github.com/eliottcassidy2000/math/commit/0915fc128199b846b5accd93d10aec1342afab8d): first boundary hit versus complete cooling distinguished by just one step, yet interior register can have arbitrarily many named high sites.
- [Older staircase strip / recursive tournament tiling](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94): binary deletion of the top dyadic layer translates into two disjoint physical strip copies; the lowest nonzero place controls block size and higher binary digits their placements.

This is a precise model of the user's requested nonoverlapping Young covers and the old Collatz dyadic valuation themes. It does not construct a counterexample to prime-gap Gilbreath: these input tapes are artificial and may only model later difference rows.
