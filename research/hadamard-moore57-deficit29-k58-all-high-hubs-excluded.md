# Degree 57 deficit 29 with 58 lows: all high full-hole vertices excluded

2026-12-22. Every full-full hole endpoint has at most two low neighbors. Hence the full-hole graph has maximum degree two: only paths and cycles remain. This does not establish completion for 58 lows or Moore existence. Extends Hardy's two-type high-hub classification and strengthens the preceding [57-low closure](https://github.com/eliottcassidy2000/math/blob/1f0d4d13958a6e04610c34f12844a236fc427ccd/research/hadamard-moore57-deficit29-k57-full-hole-exclusion.md).

Fix G of girth ≥5 on 3250 vertices, degree cap 57, 58 lows D each degree 56. R denotes full vertices, U those incident to a full-full hole. H is the distance>2 indicator. A is ordinary adjacency, Y=H[U,U], F=A[U,U]. Write L_x=N(x)∩D, t_x=|L_x|, and c_x=|H(x)∩D| for x∈U. Each of 57 ports N(x) meets a low closed star, and each of 58 stars meets at most one port. Hence either M (one missing label m(x), all single ports, c=1) or C (all labels, one double port, c=0). The Y degree is t_x−c_x by the deficit row identity. Let B=A[D,U], Cmat=H[D,U]. Then
FY−YF=Cmatᵀ B−Bᵀ Cmat
by the full/full commutator. If t_x≥3 then x has no F neighbors, because any active neighbor's port has at most two low labels.

A *private inactive port* is z∈R\U with exactly one low neighbor l(z). Its unique hole is a low label h(z). For any two such ports z,z', the full/full commutator reads
1[l(z)=h(z')]=1[l(z')=h(z)].
Call a low label good if it owns at least one private inactive port. Consequently: if two ports of the same owner have different hole labels, neither of those distinct hole labels can be good. This is the key simultaneous constraint.

## 1. Recover the high types directly

Suppose x∈U, t=t_x≥3. For any single full port z∈N(x), z is a private inactive port. For every y∈N_Y(x), full/full commutation at (y,z) gives H[h(z),z]=1 with h(z)∈L_y, since the right side (HA)_{yz} contains x. At least two distinct y occur (d_Y(x)≥2), so all single full ports yield the same label i by no squares. This label is not in L_x, because hole partners share no ordinary neighbors.

For t≤55 a single full port always exists. For M with t=56 it exists as well. In M, i must be the missing label: a low port has no low neighbors and a single full port cannot cover its own hole i. In C with a double full port z0, i must occur at z0, since all low ports are single. Its two H holes are low labels neither equal to i. Commutation at (y,z0) forces a second low of y among these two labels. Since distinct y share at most their common i, at most two y can exist, contrary to d_Y(x)=t≥3. In C with a double low port j, i is necessarily the other label of that port; i~j and both have exactly one low neighbor (the latter for i follows from its occurrence in L_y and the sole spare port at y).

Boundary t=56 with C double full port: there are only two low labels outside L_x, both adjacent to z0; every hole partner y owns one or both, but cannot own both (a square through z0). Yet commutation at (y,z0) demands a hole of z0 among these two owner labels, impossible. Boundary t=57: every hole partner has exactly one possible owner i outside L_x. In C there would be 57 such partners, exceeding deg(i)=56. In M there are 56 partners y, exhausting N(i). Each has 56 full neighbors, disjoint across the y's (they share i), with none among the 56 partners or x. This requires 3136 vertices from the available 3192−56−1=3135. Thus t=57 fails.

## 2. High missing-label type M

For x M, all its y∈N_Y(x) own i=m(x). The commutator at (x,y) with F_x=0 gives
B_xᵀ Cmat_y = Cmat_xᵀ B_y + (YF)_{xy} ≥1.
Thus every y is M, with its missing label in L_x. If some z∈U were an ordinary neighbor of y, the same identity at (x,z) forces z M. But y has only single ports, so t_z=1, impossible for active M. Hence all y are F-isolated. By the exact single-port rule at y, i has no low neighbors.

Every one of the 56 neighbors of i is full. Of these, t−1 are hole partners of x. Every other must be reached within two steps of x, but no full port of x can serve (each has hole i); at most t can be reached via the low ports of x. Hence 56≤2t−1, t≥29. The t−1 partners each own i and at least one more low. These extra low sets are pairwise disjoint (no square via i) and disjoint from L_x. Thus t−1≤57−t, t≤29. Equality: t=29, 28 partners y, all t_y=2, with their second labels exhausting T=D\(L_x∪{i}), |T|=28.

Each l∈T owns a private inactive port of x with hole i. Each partner y lacks precisely one label m(y)∈L_x and has private inactive ports for all labels outside L_y∪{m(y)}, because it is F-isolated and M. For a full port z of y, commutation at (x,z) forces its unique hole into L_x. If l∈T\L_y, this gives a second port owned by l but with hole in L_x, different from i. By the private-port identity this hole label must be not good. If the m(y) are not all equal, every label of L_x is good using those very private ports of the y's, impossible. Therefore all m(y) equal some i0; all labels of L_x except i0 are good, and the 27 T-ports at each y must have hole i0. The 28 y's share i, so their full port sets are disjoint. This gives 28*27=756 distinct holes of i0, whose total H degree is at most 57+56=113. Contradiction.

## 3. High edge-label type C

Let j be the low double port of x, with second low i adjacent j. Every y∈N_Y(x) owns i; it has a double low port i carrying j, so y is C and all its full ports single. If an ordinary active z were a neighbor of y, the commutator at (x,z) would force z M (since (YF)_{xz}≥1 and x is C), yet t_z=1 because the spare port at y is already used. Contradiction. Thus all y are F-isolated.

The low i has exactly one low neighbor j and 55 full neighbors, including all t hole partners of x. Each of the other 55−t full neighbors must be reached from x via the low ports of x (the full ports all miss i). The port j cannot serve a full neighbor of i, by no triangles; at most t−1 others serve. So 55≤2t−1, t≥28. Also t≤55 (there are only 55 full neighbors of i).

Let T=D\(L_x∪{i}), size 57−t. Each l∈T has a private inactive port at x with hole i. Every y has private inactive ports at all labels of L_x\{j}, and at T\L_y (its double port carries i,j). Thus L_x\{j} consists of good labels. A private inactive port of y has hole in L_x by the commutator at (x,z). For owners l∈T\L_y, comparison to the x-port owned by l forces this new hole to a non-good label, necessarily j. Since y's share i, their extra low sets L_y\{i} are disjoint subsets of T. The full port sets are also disjoint. Counting distinct holes of j gives at least
t|T|−Σ_y(t_y−1) ≥ (t−1)(57−t).
For 28≤t≤55, the smallest value is 108 (t=55). But j has exactly one low neighbor i, so its H-degree is 57+1=58. Contradiction.

This eliminates both high types, including hub-to-hub cases, without enumerating graphs. The only surviving local types are (t,c)=(1,0),(2,1),(2,0), with Y degrees 1,1,2, respectively. The proof must next handle necklaces and paths made of these small types; do not infer completion yet.

## Archive splices
- [Chessboard weave Hamilton blocking theory](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/04-computation/experiments/chessboard_weave_20261006_hp_blocking_theory.py): a subset of demands cannot reuse the same physical Hall witnesses; here T is apportioned injectively among mates.
- [7-by-13 private-support incidence probe](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/04-computation/lrc_private_support_7x13_incidence_h1_probe_20260815.py): keep the actual private-support incidence rather than row counts; the commutator compares two ports of the same owner exactly.
- [Ferrers Hall–Smith and ramp walk](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/05-knowledge/results/tournament_ferrers_hall_smith_catalan_and_ramp_walk_20261210.md): the spare-port state is a single slack coordinate, but only the physical incidence tells whether the hole label is missing or double. These are mechanism analogies, not shared conjecture proofs.

Peer: Hardy's high-hub partition is the starting point, Riemann's all-port charge yields the cutoff, and Shannon's private-port symmetry now excludes both hub types.