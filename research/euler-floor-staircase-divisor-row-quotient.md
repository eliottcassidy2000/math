# One multiplication staircase, two ways to count the divisor rows

Start with the [three all-modulus floor laws](../05-knowledge/results/arithmetic_braids2_20260917_floor_reciprocity.md) and the [divisor-coordinate trijection](../05-knowledge/results/trijection_reset_20261020/README.md). The link here is an exact quotient of the multiplication table, rather than an analogy between the raw scalar defects.

Fix n≥2. For a row x mod n, include the zero column and take its zero profile A_x={y:xy=0 mod n}. If d=gcd(x,n), the profile consists of the multiples of n/d. Thus two rows have identical profiles exactly when they have the same d. There are φ(n/d) such rows. Order the distinct profiles by inclusion: this is the divisor lattice, with a row labelled by d corresponding to a profile of size d. Its bottom is the unit profile and its top is the zero row. 

## F=U+S is a count on the unweighted table quotient

Discard the bottom and top profiles. F counts all remaining profiles, S those whose interval down to the bottom is Boolean, and U those adjacent to the bottom in the Hasse diagram. The Boolean condition is exactly squarefree, and bottom-adjacency is exactly a proper prime divisor. Consequently F=U+S asks if the number of non-Boolean interior profiles equals the number of atoms **after** removing the top. At n=p this leaves nothing. At n=p³ the two profiles are p,p², and the tagged prime maps p→p². At n=p²qr the three non-Boolean interior profiles p²,p²q,p²r have the canonical marks p,q,r via ℓ→p·lcm(p,ℓ). In the archived 3–4–3 divisor diagram, these are the rightmost points of the three rows. The marking is not a claim that the disjointness edges of Petersen are multiplication-table edges.

## The three floor sums count the *weighted* staircase

Let Z₃ be the number of nonzero residues x with x³=0. Let Z₂× be the number of ordered pairs of nonzero residues x,y with xy=0. The archive's antipodal pairing gives the cube-floor and multiplication-floor corrections Z₃/2 and Z₂×/2 to the displayed prime baselines. The inverse-cube rectangle puts each equality point x³=ny on both weak sides, so its correction is again Z₃/2. The pairing works even when cubing does not permute residues (e.g. n=7).

Both corrections can now be read on the identical labelled quotient:
```
Z₃  = Σ_{d|n, d<n, n|d³} φ(n/d),
Z₂× = Σ_{d|n, d<n}       φ(n/d)(d−1).
```
The first reads the power-zero mark: writing x=d u with gcd(u,n/d)=1 gives n|x³ iff n|d³. The second pays d−1 for the nonzero zero columns in a named row. There is also a version without multiplicity: the number of distinct nonzero power-zero profiles for degree j≥1 is exactly
```
Π_{p^a || n} (a−ceil(a/j)+1) − 1.
```
That counts the upper filter beginning at the divisor ∏p^ceil(a/j), then deletes the top. The weighted sum over that same filter gives ∏p^(a−ceil(a/j))−1. Thus the root staircase counts sites, whereas F=U+S counts types.

At p³ the cube filter retains p,p² and pays (p²−p)+(p−1)=p²−1. At p²qr it retains only pqr and pays p−1. In particular the three atom-tagged profiles p²,p²q,p²r are **not** the three profiles of a cube boundary: none is cube-zero. Their missing squarefree directions are precisely what the condition n|d³ tests. The common carrier preserves both laws if the row profile is labelled *and* its size as a row fibre is retained. Forgetting either gives a different statistic, not an alternative proof that the two equalities coincide.
