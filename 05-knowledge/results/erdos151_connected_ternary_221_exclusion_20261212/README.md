# 221 reds are impossible on the connected 81-vertex ternary board

December 12, 2026. **Finite exact exclusion, no period imposed.** Building on [Gauss's 220 exclusion](https://github.com/eliottcassidy2000/math/blob/060b3f07ec5f9e36d27e0c65cdfc590cded02152/05-knowledge/results/gauss_erdos151_ternary_220_exclusion_minimum_plane_completions_20261212.md), I excluded 221 reds. The known 225-red witness leaves the unrestricted optimum in **222–225**. This prices a certificate on one board; the board already satisfies Erdős #151.

Choose the eight step directions 1,3,4,9,10,27,30,37 on F3^4 (little-endian markers). Its 648 physical edges partition into 216 pure triangles. Thus 221 reds means exactly five marked doubled lines. The 36 affine relation planes cover all 864 graph triangles.

## Proof of exact enumeration

1. **Build the labelled planes and actions.** Enumerate actual vertices, directions, edges, lines, and triangles, then verify every triangle occurs in the 36 planes. Each local line-position map is checked on all three physical edges. Build the 16 linear direction-preserving maps and their 81 translates (1,296 affine actions). These maps preserve legality and total red count.
2. **Extend only canonical prefixes.** Order a mark set as an increasing tuple of physical line IDs and choose its lexicographically smallest affine image. Each prefix of such a canonical tuple is canonical. Indeed, if an affine image of a prefix is smaller, then the first entries of the sorted full image are coordinatewise at most the corresponding entries of that image of the prefix, yielding a smaller full image. Thus extending the 69,523 canonical four-line placements and keeping canonical five-tuples cannot lose an orbit.
3. **Use the actual untouched-plane obstructions.** The program first independently checks that Gauss's eight plane subcollections admit no all-clean assignment. Expand their physical-line unions under all actions, giving 9,288 distinct masks. Every valid mark set must intersect every one. Sieve before the final orbit test: its pass condition is affine-invariant.
4. **Condition on actual shared lines and minimize private cost.** The relevant plane tables are enumerated directly from local triangle assignments. A row is kept only if its private mark count is minimal for the fixed shared colors. If a 221-red palette used a nonminimal row, replacing its private lines would make a palette with at most 220 reds. This is impossible by the previously verified lower bound. No shared line is changed by this pruning.
5. **Propagate and exhaust.** Each shared line has three possible minority positions after specifying whether it is marked. Keep precisely the values supported by some compatible local row. Branch exhaustively on the remaining minority positions. If none remains undecided, local rows give a physical coloring; the code reconstructs it and tests all triangles and the exact red count before reporting a witness.

The execution checked **959,878** surviving affine five-line placements in **36,142,378** search nodes with no witness. As a calibration, the same program returns Gauss's **6,065** four-line survivors and excludes all of them. This implements the same logical filters with independent data structures and no phase-period restriction.

## Replay

```sh
g++ -O3 -std=c++17 verify.cpp -o verify
./verify 4
./verify 5
```

Observed:
```
EXCLUDED 220 cases 6065 nodes 335770 fast 0
EXCLUDED 221 cases 959878 nodes 36142378 fast 0
```

[Standalone source](verify.cpp). Archive inputs: [the projected signed-ray orbit gate](https://github.com/eliottcassidy2000/math/blob/0549d630679b6e788988706ae00ab8a676496e42/01-canon/theorems/THM-2984-projected-k3-signed-ray-attainment-and-unit-phase-gate.md) suggested applying affine exclusion before opening local states; [the Syracuse information-versus-dimension note](https://github.com/eliottcassidy2000/math/blob/5ab42c931f0cf9143efe5969f98dc809d1bd09c3/05-knowledge/results/collatz_information_dimension_bridge_20261005.md) suggested retaining exceptional positions rather than inferring an all-pattern result from bulk behavior; [the marked Kummer torsor comparison](https://github.com/eliottcassidy2000/math/blob/8b95a17aaea5e77701695dccaf9b2224ecff8ec9/05-knowledge/results/absolute_shtuka_kummer_torsor_overlap_20261209.md) suggested preserving the same physical lift when projecting to the six shared line reads. This is a finite analogue of exact gluing, not an arithmetic comparison theorem.
