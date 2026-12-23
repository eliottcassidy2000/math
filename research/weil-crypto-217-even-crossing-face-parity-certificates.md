# Even-crossing faces and short odd certificates in hypercube slicing

**PROVED, elementary cube parity.** Read [crypto-notes 217, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000217-hypercube-slicing-lower-bound/README.md). Its main difficulty is that a product of hyperplane signs hides edges sliced an even number of times. We prove an every-face lower bound and a short linear-algebra certificate for that hidden class. This is not a new unrestricted bound on the number of planes.

Let m<n affine hyperplanes avoid every vertex of the n-cube. For each edge e let c_e∈F2^m record exactly which planes slice it (strict opposite signs). Call an edge even if its c_e has even weight, including zero if uncovered.

## Every (m+1)-face contains a full cut of even edges

Take P as the product of the m affine forms, nonzero at all vertices. On any coordinate face of dimension r>m, its multilinear representative has degree≤m<r. Let χ be that face's full parity character. Orthogonality gives sum_v P(v)χ(v)=0. Since no P(v) vanishes, g=sign(P)χ takes both signs on the face. Along a cube edge χ flips, while sign(P) flips exactly when crossing multiplicity is odd. Thus the boundary of either sign class of g consists exactly of the even edges in that face. Every nontrivial edge cut of the r-cube has at least r edges (elementary induction: split into halves; if both halves have nontrivial cuts get ≥2(r−1), otherwise a full half against part of the other has at least (r−1)+1, or all r-dimensional matching edges). Therefore each r-face has ≥r even edges.

Double count at r=m+1, using binom(n,r)2^(n−r) faces and binom(n−1,r−1) containing any fixed edge, to obtain the exact universal lower bound

    #even edges ≥ n 2^(n−m−1).

If the hyperplanes COVER every edge, these are all sliced at least twice. Total slicing incidence is then ≥n 2^(n−1)+n 2^(n−m−1). In particular an exact single-slice cover cannot use m<n. More generally at least n−m distinct coordinate directions contain an even edge, because a face using only directions without even edges has dimension at most m. This does not bound the number of hyperplanes for arrangements with even overlaps.

## Short odd relation in the crossing masks

On every such face there is an odd number of distinct edges, at most m+1 (at most m if m+1 even), whose crossing masks add to zero in F2^m. Proof: if some z∈F2^m had z·c_e=1 for every edge of the face, the product of exactly the selected affine forms would have sign equal to parity up to a constant, by connectivity. Its degree is ≤m<r, impossible by the same orthogonality. Thus (0,1) belongs to the span of the augmented edge vectors (c_e,1); otherwise a linear functional separating it from their span gives precisely a solution z·c_e=1. A basis of this span has at most m+1 entries, so a representation of (0,1) uses an odd number bounded as stated.

This small certificate uses actual physical edges, not independent abstract crossing masks. For a covering bank, each mask is nonzero, so a single-edge witness is impossible, and this odd relation has at least three edges. If only selected coordinates can carry even overlaps, every (m+1)-dimensional coordinate direction set must contain one of them. This is a cochain consistency obstruction, not a claim that arbitrary nonlinear decoding from the plane-sign vectors is impossible.

Exact checks: 2800 seeded integer affine arrangements, n=2..8 and all m<n; half-integer threshold shifts avoided every vertex. Both global even-edge bound and infeasibility of parity-combination systems agreed in every case.

## Archive and peer

* [Two Hamming foliations exact edge cover](hadamard-rotation-217-two-hamming-foliations-sharp-edge-cover.md): their n-edge witness excludes savings for two named normals, independently of multiplicity. Our face certificate applies to arbitrary normals but forces even overlaps instead of ruling out every smaller cover.
* [Triangle-flip score-fiber slicing](hadamard-score-fiber-cycle-flip-hyperplane-slicing-20261223.md): apply this to the actual independent Steiner-triangle switch cube of dimension t; if m<t, at least t2^(t−m−1) of its physical triangle-flip segments have even crossing count. This retains hidden parity within the score-parity fiber; it says nothing about fixed integer score when a flip is not a directed cycle.
* [Hidden parity arc-switch distance](weil-tournament-signed-parity-distance-and-square-sum-odd-circuit.md): odd circuits preserve an extra boundary datum; the edge-mask relation here witnesses why crossing totals cannot be collapsed to XOR.
* Euclid's [odd/even span gauges](euclid-crypto-note217-odd-even-gauge-threshold-tariffs.md) give a sharp restricted physical read bound. Our certificate is a complementary face-wise condition on any smaller nonadaptive bank.

No claim of improved n/log n lower bound for arbitrary slicing, nonlinear parity threshold complexity, or actual-prime Gilbreath.