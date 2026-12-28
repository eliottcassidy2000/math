# A single-coordinate inversion forces an apex-only Hamilton descent

Let u→v in a tournament. Suppose u,v have identical orientations to every other site except a, where a→u→v→a. Then at least one of flipping a→u or v→a strictly decreases the Hamilton path count. The old core edge u→v may be held fixed. This is an all-order sufficient rule, independent of how many other marked vertices exist as long as the displayed pair agrees on them. For the two-apex transitive-core problem, it covers every adjacent coordinatewise decrease with exactly one changing bit. The simultaneous two-bit decrease 11→00 is not covered. This complements, rather than proves in full, the [finite apex-only descent census](https://github.com/eliottcassidy2000/math/commit/6507e4751d211548ece29d3ae7f9df2069cb5eb5).

## Strict decrease on the old edge, then transfer back to apex edges

Let f(x,y) be H with x=[a→u], y=[a→v], all other arrows fixed, so the input is f(1,0). Flipping the core edge u→v gives a tournament isomorphic to f(0,1) by swapping u,v, because all outside orientations to the pair agree except a's.

To compare these counts directly, paths avoiding the flipped adjacency cancel. For those using it, contract the adjacent pair to B. The relation of B to every other site besides a is identical in both orientations. Before the flip a can be placed immediately on either side of B; afterwards it can be placed on neither. Thus the second set of contracted paths is contained in the first. Strict containment holds: take any Hamilton path on the remaining sites (Rédei, or the empty path), and insert a,B consecutively in either order. Insert just before the first path vertex beaten by at least one of a,B; its predecessor, if present, beats both, so choose the order whose last member beats that next vertex. If no such next vertex exists, append the two marks. This yields a first-case path impossible in the second. Hence f(0,1)<f(1,0).

Now use the full [ordered-cover insertion polynomial](https://github.com/eliottcassidy2000/each-problem/commit/f87fe2d786970505808ee80ac42490f4893b44b6) with a as apex. The mixed coefficient of xy is −(C_uv+C_vu)≤0, both bridge orientations included. Consequently
```
f(0,0)+f(1,1) ≤ f(1,0)+f(0,1) < 2 f(1,0).
```
At least one of the two actual one-apex flips strictly descends.

Archive connections: the [weighted inversion translation](https://github.com/eliottcassidy2000/translations/commit/422b5467833ab0abe8047b001827dab1cc5ccb77) turns relative order into a count for a single apex; the [edge-marked insertion proof](https://github.com/eliottcassidy2000/each-problem/commit/f87fe2d786970505808ee80ac42490f4893b44b6) retains the backwards bridge needed for the mixed sign; the [perfect closure classification](https://github.com/eliottcassidy2000/each-problem/commit/0fbb550e9d0fb2ae9e8ef048129d7dbc9da9fbbc) likewise partitions Hamilton words by the actual consecutive cut before comparing scalars. The current result transfers the full-cube adjacent flip to an allowed subcube exactly when only one apex distinguishes the twins.
