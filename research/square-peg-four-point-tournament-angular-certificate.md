# Square pegs via the four-point projection tournament

Prompt: [square pegs, expectation, and synchronously flipped arc colors](https://app.slack.com/archives/C0CR5PHT4LR/p1797478113271209). The loop in the conjecture must be a planar Jordan curve: a path that goes out and back on a line has no square. This note proves a pointwise, scale-sensitive certificate and identifies the remaining global step. It does not prove the conjecture for arbitrary Jordan curves.

## One measured order, four joint reads

For distinct marked points A,B,C,D put u=B−A, v=D−A, z=C−A, g=C−D and h=C−B. Draw a uniformly random oriented unit vector T. The six comparisons of projected coordinates form a transitive K4 tournament, except at finitely many directions; its unique Hamiltonian path is the measured order. For vectors a,b let Q(a,b) be the probability that the signs of T·a and T·b disagree. This event is a projective arc of length angle(a,b), so Q(a,b)=angle(a,b)/π. No independence of comparisons is asserted or needed.

Define the nonnegative score
```
F = Q(u,g) + Q(v,h) + |Q(u,v) − 1/2| + |Q(z,v−u) − 1/2|.
```
The four terms are, respectively, the failure of synchrony of two pairs of opposite sides, the failure of adjacent sides to be orthogonal, and the failure of diagonals to be orthogonal. F=0 iff the marked tuple is a square, in order. Indeed the first two give g=a u, h=b v for a,b>0, and z=v+g=u+h. The third makes u,v independent, so a=b=1. The last gives (u+v)·(v−u)=0, hence equal sides. The converse is immediate. None of the four named tests can be dropped: take the right trapezoid (A,B,C,D)=((0,0),(2,0),(2,4),(0,1)) to isolate the first, exchange B and D to isolate the second, and take a non-square rhombus or rectangle to isolate the third or fourth respectively.

This yields a finite linear-expectation implementation. For the two orthogonality terms one can choose offsets after estimating the two signed two-edge correlations, or take a maximum over four fixed sign choices. N equally spaced projective directions, offset to avoid ties, estimate each probability to within 1/N, hence F to within 4/N deterministically. Averaging the unmarked Hamiltonian-path count alone always returns 1, on every configuration, so it contains no square witness.

## Stability, including almost-collapsed sides

Let L be the tuple diameter, and write δ_i=π times the i-th summand of F. If δ=Σδ_i<1/4, there is an actual square of side |u| with A,B fixed and with C,D moved by at most 6Lδ. To see this write e=z−u−v, so g=u+e, h=v+e. The two normal components of e relative to u and v have magnitudes ≤ Lδ_1 and ≤ Lδ_2. Solving these two linear equations in the plane gives |e|≤L(δ_1+δ_2)/|sin angle(u,v)|≤2L(δ_1+δ_2). Every interpoint distance is ≤|u|+|v|+|e|, so |u|+|v|≥L/2. Next
```
| |v|² − |u|² | ≤ |z·(v−u)| + |e·(v−u)| ≤ L²δ_4 + L|e|.
```
Dividing by |u|+|v| bounds the absolute length difference by 2Lδ_4+2|e|. Take w perpendicular to u of length |u|, on the side of v. Then |v−w|≤Lδ_3+2Lδ_4+2|e|. The candidates A+w and A+u+w therefore give the stated bound.

In particular, on a compact curve a sequence with L≥ρ>0 and F→0 yields an inscribed nondegenerate square: pass to a convergent subsequence of the four actual curve points, and separately use that the fitted squares' diameters differ from L by o(1). This avoids needing continuity of the sign score at zero-length vectors. The equivalent finite-mesh problem is to produce such a sequence at some fixed ρ along any uniformly refining mesh of the curve. Uniform sampling in angle does not itself supply this *spatial* lower separation.

## The hidden color layer for a parallelogram

Color the paired opposite sides by slope and give each diagonal a separate color. There are four distinct unoriented slopes in a nondegenerate parallelogram, and crossing one normal direction flips exactly its color. Independent switches of the four colors, by contrast, give 16 distinct tournaments. In all 16 the involution (A C)(B D) reverses the tournament: it reverses the two named edge pairs and exchanges each diagonal's endpoints. Among transitive tournaments this involution must reverse the total order, so there are exactly 4·2=8 such orders, all admissible in the switch bank. As the projection angle makes one full turn it traverses 8 open chambers with distinct orders (a fixed order defines the intersection of hemispheres, hence a single open arc). They are precisely the eight transitive states. The remaining eight are strong: if a four-vertex nontotal tournament is not strong it is a directed triangle with a source or sink, two non-self-converse types; the strong type has 5 Hamiltonian paths. Consequently uniform independent flips give H=1 or 5 with probability 1/2 each, while physical projection always gives H=1.

A parallelogram is a square iff the *physical probability* is uniform on the eight transitive states: chamber measures are successive angular spacings divided by 2π, so uniformity makes the two side directions and two diagonal directions equally spaced modulo π. In particular the sides and diagonals are separately perpendicular. This is not the same operation as sampling the independent hidden color bits and discarding all 5-path outcomes: that conditional sampler is uniform even on nonsquare parallelograms. Keep the chamber lengths.

For an arbitrary tournament with K independent symmetric color bits, a fixed Hamiltonian candidate path with d distinct colors survives with probability 2^(−d) if it demands a consistent sign from each color, and zero otherwise. Summing over candidate paths gives the exact mean without assuming edge independence. This general formula counts a different experiment from the geometric rotation.

## Archive transfers and open step

- [Lonely runner arc-depth law](https://github.com/eliottcassidy2000/math/commit/ae0c3b3f97dd6cabfe9c075720b7b073a8cdbd97): a scalar mean can be invariant while a marked joint angular law distinguishes configurations.
- [Collatz marked comparison wedges](https://github.com/eliottcassidy2000/math/commit/3b121497b61bbb7b23d0a1a1071c78e92b65519c): preserve the same reference mark across rotating charts; here the marks distinguish true shape from a transitive-order marginal.
- [Smoothing-cut compactness](https://github.com/eliottcassidy2000/math/commit/6084f3b0f7c77b1e89286fcffa84c32f995aa89d): a compact-family limit needs a nonzero marked witness. Here L≥ρ is exactly that condition, and the fitted-square bound transports it.
- [Cross-view Gaussian comparisons](https://github.com/eliottcassidy2000/math/commit/32f57770d48dc0a6df075bef1c8d237ca8c8eae4): identical individual comparisons can conceal structure in their joint reads.

The classical smooth result, for every rectangle shape, is [Greene–Lobb](https://annals.math.princeton.edu/2021/194-2/p04). A modern route for rectifiable curves is [The rectifiable rectangular peg problem](https://arxiv.org/abs/2412.21057). The new target of this reduction is spatial: construct low-score configurations on arbitrary Jordan curves with a lower bound on the diameter, not merely a fine angular grid or a small mean over unmarked comparisons.
