# Binary partitions count shortest Gilbreath reflection resets, with movement

Combine [Euler’s sharp reset length](https://github.com/eliottcassidy2000/each-problem/blob/336bf563f5d970a9b706e7f3589521355aa8c2b0/gilbreath/reflection-register-sharp-reset-word.md) and [Hadamard’s minimum movement](https://github.com/eliottcassidy2000/each-problem/blob/0310703081d395cf80f1a8d54d736483af66eab0/gilbreath/reflection-register-minimum-displacement-and-enumeration.md). Their two costs have an exact joint census, not just two optimizers.

Use the bounded address register on [0,A], with folds F_a(j)=|j−a| and integer centers 1≤a≤A. Take target final width b, with 1≤b<A (parity reset is b=1). Let m be the least integer with A≤b·2^m and put s=b·2^m−A. Let M be the sum of centers in a word. The number of shortest words achieving width at most b, weighted by y^(M−(A−b)), is the coefficient of x^s in

    (1−y x^(2^m))^−1
      × product_(0≤j<m) [1 + sum_(e≥1) x^(2^j e)(1 + y^e)].

In particular the unweighted count is the number of binary partitions of **any** integer from 0 through s using parts 1,2,…,2^(m−1). The words that minimize movement *and* fold count are counted by the binary partitions of **s itself** using those parts. For A=13,b=1, the distribution is 2+2y+y²+y³: of the six shortest words, two attain minimum movement 12. For deficits s<2^m the binary-part restriction in the cumulative count is vacuous.

## Exact marked encoding

Work in address composition order, the reverse of chronological register order. Let w_j be the image width after j folds. None of the first m folds can preserve width: even if every other fold halved exactly, that would give w_m≥A/2^(m−1)>b. With no stationary-width step, each center is strictly interior to the image interval. Starting at [0,A], every image therefore remains [0,w_j]. For an initial width w_j and next width w_(j+1), define e_j=2w_(j+1)−w_j≥0. There is one valid center if e_j=0; otherwise there are two. The smaller is w_j−w_(j+1), and the larger is w_(j+1), whose excess above the smaller is e_j. Mark this orientation by ε_j=0 or 1, with ε_j=0 forced at a midpoint.

Writing u=b−w_m, telescoping widths and then movements gives

    s = 2^m u + sum_(0≤j<m) 2^j e_j,
    M − (A−b) = u + sum_(0≤j<m) ε_j e_j.

Conversely, start with any such representation of s with u,e_j≥0. Set w_m=b−u and successively w_j=2w_(j+1)−e_j. Along the reconstructed sequence, 2^j w_j=A+sum_(i<j)2^i e_i, whereas w_(j+1)≤b·2^(m−j−1). Thus w_j>w_(j+1), including the smallest width, so both designated centers are legal and positive. Their locations reconstruct the original word, with order reversed for chronological output. This proves the colored generating function. At y=1 use product_(j<m)(1+x^(2^j))=(1−x^(2^m))/(1−x). At y=0 one must have u=0 and ε_j=0 on each positive e_j, giving the ordinary binary partition function with no unused slack. The global lower bound M≥A−b follows for any length from w_j−w_(j+1)≤a_j for intervals [0,w_j] on shrinking steps; more generally, directly from F_a(j)≥j−a applied to the maximal initial address, and from inclusion of the image in a nonnegative interval with lower endpoint not fixed if there are nonshrinking steps. To handle that last point without assuming the interval is rooted, note that after movement M a width can decrease by at most M: track the interval’s upper endpoint H and lower endpoint L; starting L=0, induct H−L≥A−Σ a using the three center locations. If a≤L width is unchanged; if L<a≤H, new width=max(a−L,H−a)≥H−a≥(H−L)−a; if a>H width is unchanged. Thus M≥A−b globally, and orientation-zero with u=0 attains it.

An alternative explicit unweighted bijection replaces each e_j by multiplicity e_j−ε_j and encodes the orientation bits and u in the unused slack integer 2^m u+Σ2^jε_j. Binary digits recover the exact orientations, not just the final register state. This is why dropping arc orientation changes the count from cumulative to exact.

## Check and scope

Independently enumerating the exact attainable interval transitions with all centers, including outside centers, matched the unweighted coefficient for all 3,003 pairs 1≤b<A≤78. For A=13,b=1 the six chronological words are (1,2,4,5), (1,2,4,8), (1,2,3,6), (1,2,3,7), (1,2,4,6), (1,2,4,7). The second coordinate here is the true movement, not a bounded-step approximation. The result is purely about bounded reflection drivers and does not imply that actual prime-gap differences realize any of these words or yield a clean parity state.

## Three archive draws

- [Mixed Smith minors](https://github.com/eliottcassidy2000/math/blob/da6b32911ca9a239710ca71ebf8c6b55f3cd03ba/04-computation/third_20260906_smith.py) keep literal homogeneous coordinate matrices as an independent test of valuation summaries. Here the independent test is the full interval transition, not the binary deficit calculation.
- [Tournament complement in the staircase and Cayley charts](https://github.com/eliottcassidy2000/math/blob/da6b32911ca9a239710ca71ebf8c6b55f3cd03ba/04-computation/three_geometries_cayley_complement_klein.py) separates a reflection from a scalar invariant that cannot see it. Here complementary centers have the same next width and different movement unless at midpoint.
- [The lonely-runner first-obstruction cocycle](https://github.com/eliottcassidy2000/math/blob/da6b32911ca9a239710ca71ebf8c6b55f3cd03ba/07-reflections/lrc14-first-obstruction-cocycle-generation-codex-s259.md) asks for a sidecar when a quotient drops a future observable. The orientation ε_j is the exact sidecar that resurrects movement from the width path.
