# Four zeros, two figurate axes, and a Gilbreath pulse

**Status:** Exact on a figurate tape and on a certified binary tail. Not a proof for the prime sequence. Origin: [Eliott's four-zero grid and prime difference sketch](https://app.slack.com/archives/C0CR5PHT4LR/p1797192302042819).

## Start from the two archived axes

[Session 109](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py) already gave two different operations: prefix summation on the simplex axis and adding a fixed triangular layer on the polygonal axis. It also identifies the polygonal number as the support-at-most-two truncation of the simplex count. Indeed multisets of size k on n types have exact support-s count C(n,s)C(k−1,s−1); keeping s=1,2 gives n+(k−1)C(n,2). The nonlinear experiment below preserves the distinction between those axes. The [carry-axis audit](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/05-knowledge/results/carry_prime_axes_simplex_polygonal_local_global_pollock_20261208.md) independently distinguishes their local prime gates. The [cap-two archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-decimated-cap-two-veto.md) supplies the marked binary-seam setup.

Start the seed column S₀(n) with 0 then ones, for n≥0. Write S₍d+1₎(n)=Σ_{j=1}^n S_d(j). Thus S₁=n, S₂=T_n=n(n+1)/2, and S_d(n)=C(n+d−1,d) for n≥1. This is an *anchored integration* of the step; an isolated zero with ones on both sides has a different signed derivative, a dipole. In contrast P_s(n)=n+(s−2)T_{n−1} advances in shape by adding the *same* triangular layer; P₃(n)=T_n. Higher simplex ranks change degree, polygonal shape does not.

## Exact square grid and its curried coordinates

Take integers (i,j) and u=i+j−1, v=(i−j)/2. Then
```
F(i,j) = uv = T_{i−1}−T_{j−1}.
```
The corner labels (i,j)=(0,0),(1,0),(0,1),(1,1) give exactly −1·0, 0·(1/2), 0·(−1/2), 1·0. Thin diagonal levels are half-spaced in v, integer-spaced in u. The inversion has a parity constraint: the integers u and 2v have opposite parity. In either of the two rows j=0,1 the two rays outside the center read the same triangular numbers; in the two columns i=0,1 they read their negatives, or the same magnitudes. In the full signed board every rectangle has alternating sum zero; F is a difference kernel, not a generic matrix.

Currying (fixing u first) gives v↦uv. Over the complex numbers the nonzero slices are Möbius maps of the Riemann sphere. The homogeneous two-input formula [U:V],[X:Y]↦[UX:VY] has exactly the base pairs (0,∞) and (∞,0); u=0 is a constant slice off the first base pair, not an invertible map. The parity mark is an extra lattice restriction, not a consequence of the sphere. The associated natural/half-integer triangle has an exact square identity: (n+1/2)²−1/4=2T_n. Equivalently (2n+1,4T_n,4T_n+1) is a primitive Pythagorean triple for n≥1; the average of its even leg and odd hypotenuse is 4T_n+1/2, while their half-difference is 1/2. This is a concrete parity dictionary, not a claim that three arithmetic operations have a Euclidean metric.

## Nonlinear theorem: a missing lattice zero emits a computable pulse

Put A(x)_i=|x_{i+1}−x_i|. On each full horizontal row of |F|, every sign change of F lands on an integer zero (i=j or i=1−j). Adjacent values therefore cannot have strictly opposite signs, so A(|F|)_i=|i|, A²(|F|)_i=1, A³(|F|)_i=0. The same applies to columns by symmetry. Signed difference and absolute difference do not commute in general; the lattice zeros are the certificate here.

More generally let p(n)=n+a n(n−1)/2, a≥1 integer and n≥0. Take the one-sided test tape x_n=|p(n)−c|. If c is any p(n), then A x_i=1+ai, A² x_i=a, A³ x=0. If p(k)<c<p(k+1), k≥2, put δ=2 min(c−p(k),p(k+1)−c). Then A x still equals the ramp 1+ai except at k, where the ramp loses δ. Consequently A²x is the constant a except at k−1,k, where the entries are |a−δ| and a+δ. The only possible entries of A³x are at k−2,k−1,k and are exactly
```
(||a−δ|−a|, 2 min(a,δ), δ).
```
In particular the rightmost δ survives forever at column k (its outside neighbor is always zero); the leftmost nonzero value moves one cell left per row unchanged until it reaches column zero. For k=0 or 1 use the same formula omitting negative columns, so the extinction test holds on the entire nonnegative ray. For any nonnegative threshold c, the tape is killed by A³ (or indeed by any finite number of iterations) exactly when c is in the polygonal row. The growth of x itself is not a Cramér-type gap bound.

**Exact clock.** For triangles a=1 and c=T_k+1 or T_{k+1}−1 (k≥2), δ=2 and A³ has just two adjacent 2s at k−1,k. The entire later tape is in {0,2}; the boundary entry t steps later equals 2·[C(t+1,k) odd], by Pascal addition. Its least period is the first power of two strictly above k: Lucas says all 1-bits of k must appear in t+1, and toggling the highest bit of k changes at least one output. Thus upper-layer absorption can be falsified after an arbitrarily long initially quiet boundary and the eventual exceptions can be exactly periodic. Moving the spatial coordinate to j=2i+t (one checkerboard parity per time) gives Rule 90 exactly; this is not Rule 30 or a universal-machine claim. The tape and boundary report use a larger alphabet until the stated binary step.

## Prime sketch and the actual proof obstruction

In Eliott's displayed prefix, the 3 makes the first gap 1; the repeated gaps 2,2 (3→5→7) make the zero at the second difference, beside the even 2s. A row whose first entry is 1 and whose actual remaining entries are all 0 or 2 keeps its 1, exactly. A zero next to the left boundary of a constant 2 tail then gives one boundary pulse after one step; in the bulk the same defect produces a Pascal cone. The displayed 0/2 tail is a statement about that finite prefix, not the full row.

[Chase–Hunter–Tao, §4–5](https://arxiv.org/html/2607.08712v1) explain why the global inference is hard. In their random model a bad apex forces a tower of two-valued triangles; exposing extreme input coordinates gives 2-separated allowed sets and independence pays for the union bound over tower shapes. The deterministic criterion instead assumes no long zero row segment and no very long shallow {0,d} segment for d≥2, as well as a size cap. Our explicit pulse has arbitrarily long zero regions, so it is a control case for that obstruction, not a counterexample to the criterion or a proof for primes. The sharper target for actual prime data is to rule out the indicated shallow marked segments, not just exhibit more local zero seeds.

Finite replay: 201 full-line grid slices, 43,052 shaped seams (including the endpoints), 255 boundary clocks. The replay is in the companion file [triangular-zero-grid-pulse-replay.js](triangular-zero-grid-pulse-replay.js).
