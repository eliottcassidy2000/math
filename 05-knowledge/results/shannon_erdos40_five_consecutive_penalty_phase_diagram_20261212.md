# The five-shift compatibility hole has an exact penalty phase diagram

Extend [Riemann's consecutive-shift example](https://github.com/eliottcassidy2000/math/commit/424ba40c07ac44e2c5520b0d5f1ce3c6be83bea4) at ordered cap 4 or 5. Take y=x_1 and z_λ=x_2+x_3+x_4−λx_5, for any λ≥0. Write A=min(λ,1/4) and B=min(λ,1/3).

**Entire projection.** For 0≤y≤1/2, the attainable z_λ run from λ max(y/2−1/2, 2y−1) to the following roof:

    3/4 − min(Ay, B(1/4−y))     on [0,1/4],
    1−y                         on [1/4,1/3],
    2−4y                        on [1/3,1/2].

It is convex exactly at λ=0. For positive λ the convex hull fills a single triangle of area AB/[32(A+B)], deepest at y=B/[4(A+B)] with depth AB/[4(A+B)]. The area grows as λ/64 for λ≤1/4, has a distinct intermediate regime, and saturates at 1/224 from λ=1/3 onward. At y=1/8 the exact deficit is min(λ/8,1/32).

## Why only two extra roof witnesses are needed

Use the finite compatible-Sidon-tile atlas. At any fixed y, a highest point in one compatible bank is a mixture of at most two tiles, by the two linear equations for their total mass and y value. Call a tile saturated if z_0=3/4. It must have four sites and all three positive shifts 2,3,4: a triple never contains all three, and five or more sites give z_0≤3/5. All nonsaturated tiles have z_0≤2/3.

For y between zero and 1/4, if both tiles are saturated they have y=0 and y=1/4, with high weight 4y. When neither uses shift 5 the pair is incompatible, by Riemann's high/low classification and reflected triples. Consequently a feasible saturated pair pays at least λ min(y,1/4−y). Both ways to pay are possible:
* Low {0,2,6,9} and penalized high {0,2,5,6}, giving 3/4−λy;
* Penalized low {0,4,7,9} and high {0,4,6,7}, giving 3/4−λ(1/4−y).

Both are Sidon pairs with no reversed ordered gap-pair. This is checked by writing the four triples of each tile: for the first pair the gap pairs are (2,4),(2,7),(6,3),(4,3) versus (2,3),(2,4),(5,1),(3,1); for the second they are (4,3),(4,5),(7,2),(3,2) versus (4,2),(4,3),(6,1),(2,1).

If only the low tile is saturated, then every nonsaturated tile satisfies z_0≤3/4−y/4 (for y≤1/3 use z_0≤2/3; at y=1/2 it is a 1-edge tile of score zero). If only the high tile is saturated, then every nonsaturated tile satisfies z_0≤2/3+y/3. These bounds give the two other roof candidates on the first interval. Both are attained by Riemann's penalty-free witness pairs. Taking the maximum of the four lines amounts to taking the stated minimum of the two affine penalties. A pair with no saturated tiles satisfies all the bounds just used. Above 1/4, the original bounds z_0≤1−y and z_0≤2−4y follow directly from tile size, and the original penalty-free endpoint mixtures still attain them.

For the floor, x_5≤min(1/2−y/2, 1−2y) by the tile-size bounds, and the original floor witnesses have no positive shifts, so the floor scales by λ. To fill vertical intervals inside any roof bank, add the two-point floor tiles and a suitable orientation of the floor triple {0,1,6}. Its sole signature has lengths 1,5,6, so it cannot conflict with a tile without distance 5. Each chosen roof bank has at most one tile with that distance. A Sidon tile cannot contain both chiralities of one triple, so one orientation of the floor triple always works. Therefore every intermediate point occurs without passing to a global convex hull.

## Archive transfers

[Totient theta shell phases](https://github.com/eliottcassidy2000/math/commit/8d365df41273a6e628d1196ec6b0b71a3c44f73a) suggested retaining separate regimes of the tuning parameter. [Quadratic-time blue envelope](https://github.com/eliottcassidy2000/math/commit/6866f8b559e8a7a5c4e66f7bdab43cafedce5b40) suggested bounding a whole family by its endpoint support before taking a slice. [Two-phase Artin Fejér boundary probe](https://github.com/eliottcassidy2000/math/commit/bc663bcd1d4f83dd6d99b1675f9a6755a19a5676) suggested repairing one missing branch with an independent second phase: here two different tiles pay for the same shift at opposite ends of the face.
