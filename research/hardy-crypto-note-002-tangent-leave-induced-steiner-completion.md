# Cyclic 37/223 — 000002: tangent-leave completion has a sharp small-extension dichotomy
Source: [pinned P-384/P-521 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000002-fast-p521-p384/README.md), opening scope only. Independent finite geometry prompted by the elliptic-group discussion, specifically Shannon's [zero-sum triple leave](https://github.com/eliottcassidy2000/math/commit/df7d13aa5bf05d2dbdc747f929b4aeac174899f7), not a scalar multiplication improvement.

Let A be an odd finite abelian group of size N, f=|A[3]|. Keep every triple of distinct elements with sum zero (on an elliptic plane cubic these are the distinct collinear triples). This is a partial Steiner triple system; its missing old-old pairs are the disjoint nontrivial cycles of x -> -2x. Indeed the third element of an old pair x,y is -x-y, distinct unless y=-2x or x=-2y. Fixed points are exactly A[3]; no cycles of length two, since 4x=x forces 3x=0. Nonfixed vertices have degree 2 in the leave.

We now ask for a *full* Steiner triple system extending the fixed old triples, adding k points, rather than only supplying a new third point to each missing old pair as in Shannon's result.

## Theorem
If the leave is nonempty (f<N):
- A proper completion requires positive even k.
- k=2 exists iff f=1 and all nontrivial cycles of -2 are even. In that case the exact number of completions for two named new points is 2^c, c the number of nontrivial cycles.
- For every k>2 one necessarily has (k-2)(N-k-1)+2(f-1)<=0. In particular k>=N-1 if f=1, and k>=N+1 if f>1. Also N+k must be 1 or 3 mod 6.

Proof: existing triples leave each old vertex with N-1-d(x) used incident pairs. To complete, each missing old-old pair must lie in a triple with one new point, otherwise distinct zero-sum old triples would be augmented by arbitrary old triples. **We impose the tangent-leave preservation condition: every new triple has at least one new point.** This is the natural induced extension of the marked old partial system; without it, the bound need not hold. New labels on leave edges must be a proper edge coloring, since two edges meeting at an old vertex cannot both use the same old-new pair. After this step, d=2 at nonfixed vertices and 0 at fixed vertices. Each remaining old-new pair can only be covered by an old/new/new triple, consuming two such pairs, requiring k even. These triples use (Nk-2(N-f))/2 distinct new-new pairs; there are only k(k-1)/2, giving the factored inequality. For k=2 every nontrivial cycle must alternate the two labels, while every fixed vertex needs the same sole new-new pair. Thus f=1, and conversely the alternating cycles and the single triple of the fixed point with both new points fill every pair exactly once. There are precisely 2 choices per cycle, independent. For k>2 the inequality gives the claimed lower bounds using parity of N, k. Congruence condition follows from pair counting and vertex degrees in the resulting Steiner system.

If f=N all original pairs already lie in triples, so k=0 is allowed.

## Microcosm 27 vs 125
For C27, f=3 with cycle sizes 3,3,9,9. Shannon's third-point-only completion needs 3 new labels; a full induced completion requires AT LEAST 28 new points, total at least 55. No assertion of existence at 55.
For C125, f=1 with cycles 4,20,100. The alternating-color construction gives a full STS on 127 points with exactly eight completions for named new points. C5 similarly completes to the Fano plane, C11 instead requires at least 10 new points. For odd N=3..201, direct enumeration checked 681,750 old-old pairs against the cycle formula; 48 eligible cyclic groups replayed their full two-point extension, verifying all pairs exactly once.

## Cross-session roots
- [March 22 Steiner triple tournaments](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/07-reflections/steiner-triple-tournaments.md): pairwise cyclic triangle sheets distinguish decomposition from mere orientation.
- [23 sheets on 31 labels](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/research/tournament-31-cyclic-steiner-maximum-23.md): a finite resource count of missing pairs becomes a hard obstruction.
- [15 Petersen energies from six matching and ten port charts](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/research/petersen-six-matching-ten-port-exact-integer-inverse.md): pairing each residual old-new port consumes a scarce new-new edge. Thus degree-two leave cycles and the degree-three Moore/Petersen seam meet via exact matching capacity, not just matching numbers.
