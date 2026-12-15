# No five-lane exit from the quartic island

For mask 40 at prime 84,047, the same 18 banks are closed under five-lane
swaps. Combined with the [four-swap census](gilbreath_pascal_35_lane_four_swap_barrier_20261215.md),
an exit preserving the 35-driver guarantee now needs at least six simultaneous
replacements. This is a finite fixture and does not claim a six-swap exit.

The [ordered replay](../04-computation/experiments/gilbreath-35-lane-five-swap-ordered-search.js)
branches on presence at every address, in increasing numerical order, for
each of the 18 source banks. Including any address requires that its meets
with the selected prefix are already present, and that its downset parity
agrees with the read. These tests are final because strict submasks are
smaller addresses. Both kept lanes and additions receive the same tests.
Branches that cannot complete exactly five removals and five additions
are pruned. The search exhausts the full 128-address plane at this swap
size, not just the candidates surviving a local meet-witness screen.
