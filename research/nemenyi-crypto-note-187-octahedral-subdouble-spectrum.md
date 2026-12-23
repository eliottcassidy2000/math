# Entire sub-double-minimum spectrum of binary line-even tensors

2026-12-23. Circular pass 6/223. Source [000187](https://github.com/anthropics/crypto-notes/tree/main/notes/000187-3sum-worst-to-average), geometric triangle statement in README and triangles.tex only. This is an independent pure incidence-geometry theorem on rectangular binary arrays, not a worst-to-average reduction, search algorithm, or cryptographic analysis.

Let each of d axes have n_i>=2 sites. A finite support S in their product is line-even if each axis-parallel line meets S in an even number of points. Equivalently its indicator belongs to the tensor product of the single-parity-check spaces on the axes. A box is a product of 2-element subsets, one on every axis.

**Theorem.** The minimum nonzero weight is 2^d, attained precisely by boxes. Every nonzero support of weight strictly less than 2^(d+1) is either a box or the symmetric difference of two boxes meeting in a nonempty intersection. The only possible weights in this range are
w_r = 2^(d+1) - 2^(d-r+1), 1<=r<=d.
Weight w_r for r>=2 occurs iff at least r axes have >=3 sites.

Proof: slice along an axis. Each nonempty slice is itself line-even in d−1 axes; their XOR is zero. Inductively each nonempty slice weighs at least 2^(d−1), equality a box. At least two nonempty slices are needed, yielding the minimum and its classification (two equal minimum slices). Induct simultaneously on the next possible weight: if every axis has exactly two active sites, line parity forces a single box. Otherwise choose an axis with at least three active sites. Four slices already weigh >=2^(d+1), hence exactly three are active. Each slice exceeding its minimum weighs at least 3*2^(d−2) by induction; two such slices plus a minimum would reach twice the minimum of the whole tensor. Thus at least two slices are boxes, say B,C, and their third slice is B XOR C. The original support is the XOR of two d-dimensional boxes obtained by joining each of B,C to its unique slice and their common third slice. Its weight is below 2^(d+1), hence these two boxes intersect. On any axis their pairs either agree (intersection 2) or differ (intersection 1); if they differ on r axes the intersection has size 2^(d−r), yielding w_r. The base d=1 consists of even subsets, below size4 only 2 points. Conversely such pairs of intersecting boxes realize every listed weight when the required active axes have three sites. In particular there is no intermediate weight between 12 and 14 on a 3-axis tensor, or between 28 and 30 on four axes.

**Exact counts** (named supports, not up to permutations).
- w_1=2^d: product_i binom(n_i,2).
- w_2: sum over pairs of active axes J of 6 product_(i in J) binom(n_i,3) product_(i outside J) binom(n_i,2).
- w_r, r>=3: sum over r-element subsets J of axes of 3^r*2^(r−1) product_(i in J) binom(n_i,3) product_(i outside J) binom(n_i,2).

Proof: the active differing axes have three sites, the others two, and these are read directly from the support. At r=2 the core is exactly a 3-by-3 six-cycle (complement of a perfect matching), giving 3!=6. At r>=3 in every active axis the common site has a heavier slice (2^d−2^(d-r+1)) than the two exclusive sites (2^(d−1)). Hence the common point is uniquely determined in every active coordinate; the remaining two sites may be assigned to the two boxes in 2^(r−1) ways up to overall swap. Choose each common site in 3 ways. Uniqueness of this representation follows by looking at an exclusive slice: it determines which exclusive sites of the other axes belong to the same box. Thus the formula counts each support once. This is stronger than giving just the second weight or the 27-cell enumerator.

**Replay.** Enumerated coefficient combinations of the standard line-even tensor basis (each axis vectors e_0+e_i) for shapes 3x3, 3x3x3, 3x3x4 and 3x3x3x3. Below double minimum the respective counts were:
- 4:9, 6:6
- 8:27,12:54,14:108
- 8:54,12:180,14:432
- 16:81,24:324,28:1296,30:648
All fit the closed formula. Over 65,000 tensors checked in the last shape alone.

## Archive bridges
[Octahedral packet current realizability](https://github.com/eliottcassidy2000/math/commit/edae46eb836e4e071fc00d326a7b04a2e3243647) is the 8-face carrier.
[Row/column/diagonal ghost kernel](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/prime_cycle_surfaces_20261207/GHOST-SPHERE.md) distinguishes local line balances from extra constraints.
[October golden difference diagonal](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/difference_diagonals_golden_phase_recursion_20261004.md) supplies a second overlap carrier for the geometric dyadic deficit ladder. The exact count keeps the common site on every active axis rather than only the total cancellation. This is related to but not the same as full tensor independence at higher moments or actual-prime Gilbreath.
