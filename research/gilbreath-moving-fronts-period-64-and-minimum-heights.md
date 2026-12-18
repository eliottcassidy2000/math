# Nine moving fronts reach period 64, at minimum height 40

For the [synthetic zero-corridor front evolution](./gilbreath-many-moving-fronts-dyadic-periods.md), the [sharpened period bound](./gilbreath-four-moving-fronts-no-extra-doubling.md) is attained through width nine. The vector

    (40,13,19,0,6,2,0,2,0)

is already on a cycle of **least period 64**. At widths five through nine the minimum initial maximum for the largest possible period is exactly:

| Width | Largest period | Minimum height | Periodic witness |
|---:|---:|---:|---|
| 5 | 4 | 1 | (1,0,0,0,0) |
| 6 | 8 | 8 | (8,0,0,7,2,0) |
| 7 | 16 | 11 | (11,0,0,9,2,0,2) |
| 8 | 32 | 27 | (27,0,0,22,5,1,7,1) |
| 9 | 64 | 40 | (40,13,19,0,6,2,0,2,0) |

These are heights of integer moving-front states, not of a prime sequence.

## Exact periodic-prefix search

The global height never increases. Therefore if an initial state of height ≤M ultimately attains a specified period, it attains it on a periodic state of height ≤M. This removes the need to enumerate all initial transients or guess a maximum time.

The first two entries in a periodic state must be fixed: choose (a,b) with 0≤a≤M and 0≤b≤a, or any b≤M when a=0. If a prefix has least period p, write down its last two coordinate traces at a representative phase, and compute the one-period return F on each integer x∈[0,M] for the next coordinate. A periodic extension must satisfy F(F(x))=x by the isometry bound. It has new period p if F(x)=x, or 2p otherwise. For a reflected pair choose only the smaller x; x and F(x) represent the same extension with the prefix phase repeated after p. Starting with all fixed prefixes this procedure therefore enumerates all periodic extension orbits, once each up to phase.

From width five onward, a width-K state attaining 2^(K−3) must attain the corresponding upper bound at every intermediate width: no omitted factor of two can be recovered later. The search can discard all smaller-period prefixes when targeting the upper bound. The [standalone replay](gilbreath-moving-fronts-period-64-and-minimum-heights-replay.js) finds no qualifying orbit at (M,width)=(7,6),(10,7),(26,8),(39,9). It finds two width-eight orbits at height 27 and two width-nine orbits at height 40, and checks the displayed witnesses directly. Height zero cannot produce the width-five example, so that minimum is immediate.

This improves the known period-32 witness both vertically (minimum height 27 at width eight) and horizontally (another full doubling at width nine). It neither establishes continued doubling at every width nor imports the synthetic zero corridor to the actual prime wall.
