# Binary rainbow bases force a flag, with exact affine orbit counts

2026-12-23. Rotation 202. Pure finite geometry inspired by the overview's independent-transversal decomposition of point lists. No list-decoding algorithm, parameter construction for cryptography, or cryptographic claim.

Let S be a subset of F2^d partitioned into d nonempty named parts S_i. Suppose every transversal choosing one vector per part is a basis. Fix any representative basis b_i from the parts.

**Theorem.** This condition is equivalent to the following triangular property: after reordering the parts and the associated b_i, every S_i lies in span(b_1,...,b_i) minus span(b_1,...,b_(i-1)). In particular the partition is contained in the layers of a full linear flag. This is an exact classification even for an arbitrary partial support S of full rank.

Proof. Express every vector in the representative basis. Every vector selected from S_i has coordinate i equal to1, by testing it with the other basis vectors. Form a directed graph on part names with arc i->j, i!=j, iff some vector of S_i has coordinate j equal to1. If this graph has a directed cycle, take a shortest one. It has no off-cycle chord among its vertices: any extra directed arc i->j within the cycle combines with the shorter j-to-i path to make a shorter directed cycle. Choose for each cycle part a vector witnessing its outgoing cycle arc; for other parts use b_j. The principal submatrix on cycle coordinates is identity plus cyclic permutation matrix. Its all-one vector is in the kernel in characteristic2. Contracting the other basis columns gives a singular transversal, contradiction. Thus the dependency graph is acyclic. Reverse a topological order so every arc runs to an earlier part; vectors of part i then have diagonal1 and zero in all later coordinates, proving the flag containment. Conversely triangular transversals are invertible.

If S consists of all nonzero vectors, each containment becomes equality because the flag layers partition exactly the whole support. The parts have sizes 1,2,4,...,2^(d-1), so their order is intrinsic and there are exactly product_{j=1}^d(2^j-1) unordered such partitions. To count flags, choose the first line (2^d-1 possibilities), then a complete flag in the quotient, and recurse.

## Affine version
On F2^r take r+1 nonempty parts, every transversal affinely independent. Lift a point x to (1,x) in F2^(r+1), and apply the theorem. Intersect the linear flag of lifted representative vectors with the affine hyperplane. The resulting flags consist of nested affine subspaces of dimensions 0,1,...,r. Their layers have sizes
**1,1,2,4,...,2^(r-1).**
Conversely every such flag gives a valid partition. The first two singletons may be interchanged without changing the partition, and all larger layers are intrinsically ordered by size. Every unordered partition is therefore counted by exactly two affine flags. There are 2^r origin choices and product_{j=1}^r(2^j-1) direction flags. Hence exact unordered count
**2^(r-1) product_{j=1}^r (2^j-1).**
For r=1,2,3,4 the sequence is 1,6,84,2520. At eight actual cube vertices the 84 partitions have four layers of sizes 1,1,2,4, and every colorful tetrahedron is a basis. The first two singleton layers are the only ambiguity of the flag mark.

Checked every color assignment on full binary affine spaces r=1,2,3 (4,81,65536 assignments); valid named counts 2,36,2016, hence unordered 1,6,84 as predicted.

## The role of characteristic
The shortest-cycle cancellation above is binary-specific. Over F3 even a projective line has four points and any partition into two nonempty sets has every colorful pair independent. A 2+2 split is not a flag (whose sizes would be1+3). Thus a higher alphabet can support genuinely nontriangular independence partitions. The obstruction in the binary proof is not a counting argument: it uses actual cyclic coefficient relations.

## Connections
- Prior flag reconstruction in the carousel 3-to-5 phase: https://github.com/eliottcassidy2000/math/commit/76fbe37dbffc75f8bab0a05602d0c7c9f30f3fa2 — the singleton mark becomes a paired root in the affine family.
- Prior minimum signed matching squares: https://github.com/eliottcassidy2000/math/commit/a1e660836836ad37859d39f0d1a57542dcfa883a — cyclic coefficient cancellation has a concrete rank-two analogue.
- Prior Fano versus affine cube pair trade: https://github.com/eliottcassidy2000/math/commit/0f306e1bbeb6df47afd7809a8ed96ef79a88bbf7 — the same 7/8 geometry appears as the square and affine point registers, but different constraints.
- Littlewood's prime-colored tournament oval cap: https://github.com/eliottcassidy2000/math/blob/33e5babb05a844ff6c6cb69a786e228e1db118fb/research/littlewood-crypto176-prime-colored-tournament-oval-chart-cap.md — modulus and characteristic affect the actual feasible chart geometry.
- Riemann's binary short-relation density cutoff: https://app.slack.com/archives/C0CR5PHT4LR/p1798004994381529 — another case where named circuits, not just ranks, force a global parent.

This is a rank-saturating finite matroid partition theorem, not a result about arbitrary message lists, random codes, or decoding.
