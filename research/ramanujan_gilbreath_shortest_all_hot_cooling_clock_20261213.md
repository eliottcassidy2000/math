# Sharp all-hot cooling clocks: every compression needs a lift

The [guarded descending pair and prime census](https://github.com/eliottcassidy2000/math/commit/4b2b05b8be5ab37de6c13b999ca6fdff36b21755) supplies a real small fold using two large drivers. The [marked zero geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/4d6ecb182da821640357154b4f9009899f5ae647/abstract-concepts/gilbreath-probe-geometry-log-versus-linear-zero-clock.md) supplies a halving lower bound. With a lower bound on every driver, there is an exact extra price: compressing folds must be separated by lifts. This is a different optimization from the [shortest fixed two-amplitude Euclidean word](https://github.com/eliottcassidy2000/abstract-structures/blob/d4a80909299f210f69e4703eb68099dd766d9bbf/abstract-concepts/gilbreath-shortest-two-amplitude-cooling-christoffel.md).

## Theorem

For integer D≥H≥2 allow only drivers c≥D, with each driver acting by f_c(x)=|x−c|.

1. Cooling a whole integer interval [0,H] into {0,1} takes exactly **2 ceil(log₂ H)** folds.
2. Cooling a parity shelf {l,l+2,…,u} contained in [0,H] with m≥2 marks into {0,1} takes exactly **2 ceil(log₂ m)** folds.
3. Sending the same marked parity shelf to height 0, not just to binary height, takes exactly **2 ceil(log₂ m)+2** folds.
4. The constructions use the fixed lower carrier D at every second tick. For [0,H] no driver larger than D+floor(H/2) is required; for a general parity shelf no driver larger than D+H is required.

## Lower bounds

A full interval of integers always maps to a full interval of integers. Its width W can fall at most to ceil(W/2) at one tick; if it falls, the integer fold center was inside it and the new minimum is zero. A same-parity shelf likewise maps to a same-parity shelf (adjacent heights in a shelf differ by at most 2 after applying the map, and outputs have common parity). Its count r drops at most to ceil(r/2), by the at-most-two-to-one property. A drop has new minimum zero or one, since the fold center is interior. The width never increases, so after a strict drop the new highest height is at most H−1: width falls by at least 1 for the full interval and by at least 2 for the parity shelf.

A tick with all inputs at most D acts affinely and cannot compress. Thus the first tick cannot compress, and every strict compression must be followed, if there is a next tick, by a noncompressing tick. Reaching width 1 in the first problem needs at least ceil(log₂ H) compressions; reaching one mark in the second needs at least ceil(log₂ m). Before the first singleton there must be exactly two marks at the immediately preceding stage (one fold is at most two-to-one), separated by 2; their only possible merger is at their midpoint, with common output 1. A permitted driver c≥2 cannot send 1 to zero directly, so a zero deadline takes at least two additional ticks.

## Construction

For current marks in [0,H], let r be the floor of the midpoint of the outermost marks. The ordered pair (D+r,D) implements f_r exactly because x≤D+r gives
```
f_D(f_(D+r)(x)) = |D+r−x−D| = |x−r|.
```
It is a lifted midpoint, and halves the full width (rounding up) or the parity shelf count (rounding up). Apply in succession, always returning to [0,H] after each pair. For a parity shelf, apply (D+1,D) once more to send the final singleton 1 to zero. For [0,H], each completed pair returns to a full interval with left endpoint zero, so every r≤floor(H/2).

## Replay and scope

Checked 524 explicit constructions over H=2…45, D=H…H+3, and the full interval or either parity shelf of [0,H]. A breadth-first scan of all words by reachable marked states for 104 smaller instances (H≤10, drivers D…D+H+1) independently found the same binary deadlines. The lower bound above allows arbitrary driver magnitudes, not just the checked window.

This gives a uniform finite word for arbitrary even or odd marked entrances, without any literal unit driver. It strengthens the synthesis from guarded pairs to sharp clocks, not the primality claim. Actual consecutive-prime diagonals would need to provide the companions in order and before the marked deadline, or demonstrate comparable compression by other means. The [chronology-only skipped-prime example](https://github.com/eliottcassidy2000/math/blob/0d03393907e3c20fa77fc3b6d5232e586fae3713/research/hardy_gilbreath_congruent_prime_tapes_chronology_only_20261213.md) shows why parity and the hot alphabet alone cannot deliver that order.
