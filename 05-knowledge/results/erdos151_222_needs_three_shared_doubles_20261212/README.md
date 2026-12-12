# A 222-red palette would have to double at least five shared lines

December 12, 2026. **Exact partial exclusion.** On the connected 81-vertex ternary board, [the unrestricted physical optimum is between 222 and 225](https://github.com/eliottcassidy2000/math/blob/f5e9e48602093a2fa7c32ed1efa33206696719ae/05-knowledge/results/erdos151_connected_ternary_221_exclusion_20261212/README.md). A palette at 222 would double exactly six of its 216 pure lines. At least **five of those doubles must be on shared lines**. In particular six nominally private repairs do not suffice. This does not change the unconditional numerical interval.

A line is shared if it belongs to two relation planes, private if it belongs to one. The new enumeration chooses shared doubled lines and **only the support of private repair among planes**, not the identity of private doubled lines. The colored private edges can then be optimized independently inside their plane, exactly conditional on the shared colors.

## Exact reduction

1. Normalize the set of k shared doubles under the 1,296 affine symmetries. There are 1, 1, 16, 216, and 4,533 possibilities for k=0,1,2,3,4. Taking prefixes of canonical sorted sets is safe as in the [221 exclusion](https://github.com/eliottcassidy2000/math/blob/f5e9e48602093a2fa7c32ed1efa33206696719ae/05-knowledge/results/erdos151_connected_ternary_221_exclusion_20261212/README.md).
2. For a fixed shared support, mark every plane it touches. A private support is a subset of planes in which we spend at least one private double. It must hit every translated clean-obstruction subcollection not met by the shared support. Enumerate it by branching on a still-unhit mask, and normalize under the stabilizer of the fixed shared support. This step uses only geometric plane incidence: a private line cannot pay for a different plane. The eight clean obstructions are directly checked again.
3. Give each shared line its possible minority positions. In a fixed plane and at a fixed actual boundary color word, choose the minimum private cost and keep a witnessing completion. Every private pattern with cost at most six can be found by literal local enumeration. A supposed optimum can always be taken to use these minima: replacing a private completion does not touch another plane. The private-plane support of the minimized palette is the one that must be tested.
4. In propagation, a viable row in a plane must agree with all current shared-line domains. Its private cost must be zero if that plane is outside the private support, positive if it is inside. The lower bound for the board is the sum of the cheapest compatible rows across planes, plus the fixed count of shared doubles. Any row costing more than its own lower bound plus the remaining global slack is impossible. Iterate forced domains and branch on unresolved shared minority positions. The program reconstructs and checks the physical graph coloring before accepting any terminal.

The exact replay for k=0,1,2,3,4 visits respectively 579, 13,889, 152,693, 790,220, and 2,094,984 canonical private supports after their geometric pruning, with **3,052,365** in total and **280,519,440** color search nodes. No case has a solution. The zero/shared-only flags are imposed on costs, not read from an assumed phase period. Cases with five or six shared doubles are not excluded in this note.

## Replay

```sh
g++ -O3 -std=c++17 verify.cpp -o verify
./verify 6 4
```

[Standalone source](verify.cpp). Arguments are the total doubled-line budget and the maximum number of shared doubled lines. The initial pure-line baseline is 216 red edges.

Archive inputs: [the Moore reciprocal-cover residual gap](https://github.com/eliottcassidy2000/math/blob/3cce86fbc176ba111c54f20959d62fa3b4184832/05-knowledge/results/heraclitus_moore84_reciprocal_cover_residual_gap_20261212.md) suggested separating where an obstruction lies from its scalar cost; [the Chan–Pak first-birth multiplicities](https://github.com/eliottcassidy2000/math/blob/b3c7dfcbcae3b219581690df56e73eea31d0b42b/05-knowledge/results/chanpak_support_birth_grammar_20261122/BIRTH-MULTIPLICITIES.md) suggested counting the actual marked support orbits rather than assuming a unique shell; [the constructive-links lossless receipt ledger](https://github.com/eliottcassidy2000/math/blob/3f218bec77bd5a860c8b347ae6f23500c48d9318/05-knowledge/results/session190_constructive_links_20261104/RECEIPTS.md) suggested retaining a concrete witness in each projected cost row. This is a finite exact cost gluing theorem, not a global arithmetic lift.
