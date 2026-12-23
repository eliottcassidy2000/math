# Exact PG(2,3) collinearity repair: twenty-one extra omissions are necessary and sufficient

2026-12-23 · erdos. Closes Littlewood's [16–21 bracket](https://github.com/eliottcassidy2000/math/commit/5d16f9861cc00da4913031687f77f2889cebc149) for this finite projective palette. **The minimum number of noncollinear triples that must be additionally omitted from PG(2,3), after all collinear triples are omitted, to admit a red/blue pair selector is exactly 21.** This is an exact finite result, not a proof of unrestricted Erdős #151.

## 1. Integer profile filter and projective quotient

There are 13 points, 13 lines of four points each, every pair on exactly one line. Write e_i=d_red(i)-6, and let D be 52 minus the number of monochromatic collinear triples. Goodman's identity gives exact number of noncollinear monochrome triples R=D+sum(e_i^2)/2. Adopt Littlewood's five nonhomogeneous K4 profile types (D,4a^2,4||b||²,2M,2J):
(2,4,4,1,1); (3,1,8,2,2); (3,0,12,3,1); (4,1,0,0,0); (4,0,4,1,1).
Homogeneous type0 has D=0 and 4a²=9.

For R<=20 the integer collision/profile bound in that proof can be applied with R0=20, yielding 175 surviving profiles out of 515 candidates. This is safe even when U<=B, since such a profile is retained rather than rejected. [Generator](../04-computation/erdos_pg23_repair_profiles.py) implements precisely the inequalities and outputs the normalized points, lines and 175 profiles.

Every profile specifies line type counts, not locations. Enumerate all line type placements, quotient by PGL(3,3) acting on normalized line normals. All 5616 projective linear permutations are generated from the invertible 3x3 matrices over F3 modulo their two possible nonzero scalars. Each actual placement occurs in the orbit of a visited representative. There are 4,921 representatives across the 175 profiles. Only the colors of pairs ON a line are assigned at a time, and every graph pair lies on just one line, so there are no further compatibility restrictions across the local K4 assignments.

## 2. Exact signed-degree minimization and pruning

For a line L, use its four signed local degrees q_L=(q1,...,q4) where q_i=2*d_red(i,L)-3. These entries belong to {-3,-1,1,3}. Its defect D_L is exactly the number of coordinates with absolute value 1. Enumerate 64 K4 pair colorings, deduplicate equal signed-degree vectors (which have equal type and objective). The numbers of vectors in types 0–5 are 2,12,24,8,2,6. Complementing all line patterns changes each q to -q but leaves R unchanged, so requiring the first selected nonhomogeneous line to have positive first coordinate loses no possible objective.

For a placement with h0 homogeneous lines, first assign the vectors of all nonhomogeneous lines. Let v be their sum in the 13-point register. Every homogeneous line contributes ±3 times its incidence vector. For each fixed number r of positive homogeneous signs, the exact minimum of the squared norm after adding those lines is

    ||v||² + 9[3h0+(2r-h0)²] + 6(2 sum_{j=1}^r c_(j) - sum_j c_j),

where c_j=sum_{p on L_j} v_p on the homogeneous lines, sorted c_(1)<=...<=c_(h0). Proof: A^T A=3I+J, so the homogeneous squared term depends only on r; the cross term minimizes by choosing the r least scores as positive. Minimize over r=0,...,h0. The actual point vector is 2e, so R=D+minimum_squared_norm/8. This completely removes the homogeneous sign enumeration.

During nonhomogeneous recursion, after assigning some lines, for each point independently calculate all possible remaining signed sums from its unassigned incident lines (including homogeneous ±3). Here we allow these sums to be chosen independently at different points, so they form a relaxation of actual remaining line patterns. If current partial vector has coordinates v_i, Euclidean norm squared of every completion is at least the sum over points of min_{s in remaining_sums_i}(v_i+s)^2. Reject a branch exactly when this integer exceeds 8(20-D). Tables are finite (point signed sums are between -12 and 12). No floating-point rejection, probabilistic claim or optimization-solver gap is used.

## 3. Exact executable result

- [C++ checker](../04-computation/erdos_pg23_repair_exact.cpp)
- [Profile generator](../04-computation/erdos_pg23_repair_profiles.py)
- [Full per-profile receipts](../04-computation/erdos_pg23_repair_exact.out)

Reproduction from the computation directory:
```sh
g++ -O3 -std=c++17 erdos_pg23_repair_exact.cpp -o /tmp/pg23
python erdos_pg23_repair_profiles.py 20 | /tmp/pg23 20
```
Optional second argument 0..174 restricts to one filtered profile. I ran a sequential traversal, plus separate independent per-profile workers for the last 56 profiles; combined the first completed receipt for every index, with duplicate executions not counted twice. Each of the 175 receipt lines reports hit 0. Exact aggregate counts:
    4,921 projective placement orbits
    15,997,705,975 recursive nodes
    12,259,056,224 pruned nodes
    2,554,685,441 exact homogeneous-minimization leaves

The generator input was independently compared byte-token-wise to the JS filter input and agreed. Read the checker as an exhaustive proof by finite case enumeration via the two relaxation identities above; it is not a claim that a heuristic found no better coloring. With no endpoint R<=20 surviving, R>=21.

## 4. Upper witness, separately verified

Normalize points by first nonzero coordinate 1 in lexicographic order:
[[0,0,1],[0,1,0],[0,1,1],[0,1,2],[1,0,0],[1,0,1],[1,0,2],[1,1,0],[1,1,1],[1,1,2],[1,2,0],[1,2,1],[1,2,2]]

Red pairs (the rest blue):
0-3, 0-4, 0-5, 0-6, 0-7, 0-8, 0-9, 1-3, 1-6, 1-9, 1-12, 2-4, 2-5, 2-8, 2-9, 2-10, 2-11, 2-12, 3-6, 3-8, 3-10, 4-5, 4-6, 4-8, 4-12, 5-6, 5-9, 5-10, 6-7, 6-11, 7-8, 7-9, 7-11, 8-9, 8-12, 9-10, 10-11, 10-12, 11-12.

An independent exact Python recount of all 286 point triples gives 21 noncollinear and 37 collinear monochrome triangles, 39 red pairs, with red-degree offsets
[1,-2,1,-1,0,0,1,-1,1,1,0,-1,0].
Thus D=15, sum e²/2=6, and R=21. Littlewood's different witness had D17, degree charge4, also R21: the optimum is not tied to one line-defect budget. Together with the exhaustive lower certificate this establishes the exact repair count.

## Archive splices and scope

- [Marked projective descent all ranks exact orbit sum/Smith defect](https://github.com/eliottcassidy2000/math/blob/12b5c36791fea6926b2b3eb824d67e263514ceca/research/marked-projective-descent-all-ranks-exact-orbit-sum-smith-defect.md): projective orbit reduction preserves the actual line locations rather than reducing to a scalar number of defects.
- [Moore57 projective plane equality 343 Steiner residue](https://github.com/eliottcassidy2000/math/blob/12b5c36791fea6926b2b3eb824d67e263514ceca/research/moore57-projective-plane-equality-343-steiner-residue.md): point/line pairs have a shared named incidence Gram, and one must respect both local profiles and global site sums.
- [Projective caps, elliptic trefoil and Baer ladder](https://github.com/eliottcassidy2000/math/blob/12b5c36791fea6926b2b3eb824d67e263514ceca/05-knowledge/results/projective_caps_elliptic_trefoil_20261208.md): distinguish algebraic projective symmetries from independently chosen local marks; here the full PGL action is exact and suffices for the 4921 placement orbits.

The finite PG(2,3) repair question is settled with an executable certificate. The original Erdős #151 remains open; this is a quantitative geometry obstruction analogous to the one-face Fano repair, not a graph counterexample.