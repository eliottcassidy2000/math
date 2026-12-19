# Only 30 tail cells need depth sixteen to reproduce the Gilbreath reset

[Euler's uniform-depth lower bound](https://github.com/eliottcassidy2000/math/blob/ddb0ec2c28364dbe7d306f6090b3d98cc5e07a1b/research/euler-gilbreath-tail-cone-depth-sixteen-sharp.md) says that uniform depth 15 fails after the [15-colored-row cutoff](https://github.com/eliottcassidy2000/math/blob/ad682fc1ad38ad7ff42b4226a6f17d1e43ef31db/research/gilbreath-sixteen-colored-rows-uncolored-tail-reset.md). But depth sixteen is very sparse. Among the **537,471** tail cells through the binary reset at row 81, exactly **30** need depth sixteen to reproduce their exact full-depth supports. Just **one** of those 30 is on the wall, at row 26; the others include sites as far right as index 6436. Moreover **534,506** cells need no more than depth two.

The named [2,965-cell exception schedule](https://github.com/eliottcassidy2000/math/blob/c3811a87dbf478261baa5018b85e4b1937155455/04-computation/gilbreath-sparse-uncolored-cone-schedule.json) uses depth two everywhere else. Its [independent replay](https://github.com/eliottcassidy2000/math/blob/cc928871f207e8c2341011426c267f7a5737c31c/04-computation/gilbreath-sparse-uncolored-cone-replay.js) takes that schedule as input rather than rerunning the uniform deep audit, checks each wall, and reproduces the row-81 binary reset without any post-cut measurements.

## Exact allocation certificate

Fix the full uniform depth-16 supports row by row. In one cell, hold all earlier supports fixed. A depth-d candidate cone truncates to a legal cone at any shallower cut. Therefore the depth-d supports are nested, and their sizes suffice to test equality with the depth-16 support. Compute the latter once for each cell; if its size equals the one-step support size, record minimum depth one. Otherwise binary search for the first depth whose size equals the reference. This preserves the full support, not merely parity or its maximum.

Conversely any policy reproducing every reference support has those same earlier domains, by induction. It cannot use a smaller depth at any cell than the local minimum just computed. This yields an exact minimum **for reproducing the reference supports**; another valid wall certificate could keep wider supports and use fewer exceptions. To replay the simpler schedule, round local depth one up to two. At fixed earlier domains, depth two still lies between the minimum-depth and depth-16 sets, so this rounding cannot change the result. The separate schedule replay checks the claim without comparing against baseline arrays.

| Minimum local depth | Cells |
|---:|---:|
| 1 | 530,746 |
| 2 | 3,760 |
| 3–5 | 2,254 |
| 6–10 | 516 |
| 11–15 | 165 |
| 16 | 30 |

Only 12 cells on the wall need depth greater than two. The others are named off-wall cells; using a high depth merely on the wall loses information. Summing the scheduled depths (a bookkeeping proxy, not a runtime bound) gives 1,083,817 instead of 8,599,536 at uniform depth sixteen, about 12.6%. The normal replay performs 16,438 nontrivial cone searches; the optional Node.js `--audit` flag reruns the full census and checks the exact schedule.

Archive connections: [the six-chunk erasure banks](https://github.com/eliottcassidy2000/math/blob/45006b6184a5f6354feadb98c27a573563b65b0c/research/gilbreath-six-chunk-adaptive-erasure-banks.md) distinguish a useful bank from a lower bound; [marked guard retiming](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) keeps physical read positions; [spherical memory via named probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) retains the exact common data before compressing. This concerns the measured finite panel with supplied first fifteen difference-row colors and cap 36, not an infinite wall proof.
