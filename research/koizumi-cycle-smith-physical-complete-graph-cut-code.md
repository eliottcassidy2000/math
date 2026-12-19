# Both Koizumi seam signs have the same physical binary cut code

Starting from [Kaczynski's negative Smith theorem](https://github.com/eliottcassidy2000/math/blob/e8b5f0d58b0bc09e8ba7d978a178dd7a60594379/research/koizumi-negative-cycle-fold-and-smith-defect.md) and [Euler's positive Smith theorem](https://github.com/eliottcassidy2000/math/blob/3ac6b7fecbece3a15f4487583b3afa1f645980a5/research/koizumi-positive-cycle-complete-smith-form.md), retain the actual physical sites, not just the mod-2 dimension. Let h=2m be the even cycle length, n the odd height parameter and d=gcd(h,n)=gcd(m,n). Put R=m/d and s=n/d. The empty or d=1 code is zero.

**Exact physical dictionary.** On either checkerboard shore the binary kernel is the complete-graph cut code on d named positions, with each unordered pair repeated 2Rs times, plus identically zero reads on layers i divisible by d. This is true for either seam sign. For a class of cuts with w marked positions on one side, the full physical support has size 2Rs·w(d−w). For the negative seam this kernel is the `F₂`-dual of the *whole* integral cokernel. On the positive seam it is only the binary dual of the free directions, because the other integral slot n/d is odd.

## Derivation

Over F₂ the seam signs agree. After choosing one shore, take its first-layer coordinates as a polynomial in y=z², thus in F₂[y]/(y^m−1). The layer recurrence with zero layers 0 and n multiplies the first layer by a unit shift times the sliding window of length i. The final condition therefore multiplies by F_n(y)=1+y+⋯+y^(n−1). Since n is odd, gcd(F_n,y^m−1)=F_d=(y^d−1)/(y−1). The annihilator consists of the multiples of
```
(y^m−1)/F_d = (y−1)(1+y^d+⋯+y^((R−1)d)).
```
So the first layer is a repeated even-weight d-word a. Write it as a_j=f_j+f_(j−1) with indices modulo d. The cut potential f is unique up to a global bit flip. Index row i by the appropriate unit shift of its shore's y-coordinate. Then the read at (i,j) is
```
Σ_(l=0)^(i−1) a_(j−l) = f_j+f_(j−i).
```
There are s layers of each nonzero residue i mod d, and R sites with each j mod d in every such layer. Thus the pair {u,v} occurs Rs times for each of its two orders. Zero-residue layers see nothing.

## Sharp physical banks

A bank defines a multigraph on the d positions, with one edge per retained site. Its minimum nonzero codeword weight is *exactly its minimum cut*. For a fixed bank to recover the marked cokernel character despite T wrong bits and E known erasures, the cut minimum must be at least D=2T+E+1. This is both necessary (split a shortest difference after erasing E coordinates) and sufficient. In particular for odd d≥3 the exact minimum reads are

| Required distance D | Minimum sites | A bank |
|---:|---:|---|
| 1 | d−1 | spanning tree |
| 2 | d | cyclic order |
| 3 | (3d+1)/2 | cycle and near-perfect antipodal chord bank |
| 4 | 2d | doubled cycle |

For D≥2 the degree lower bound is ceil(dD/2). At D=3 write d=2k+1 and add the chords {i,i+k} for 0≤i≤k to the cycle. Every vertex has a chord; a two-edge cut of the original cycle has a smaller cyclic interval of at most k consecutive vertices, too short to contain both endpoints of any chord. Hence it acquires a crossing chord. Multiple copies are available even for d=3. The explicit physical distance means the large-area bulk can be replaced by a linear-sized bank without pretending different read sites are error-free.

## Replay

For (d,R,s)=(3,1,1),(3,2,3),(5,1,1),(5,2,1),(7,1,1),(9,1,1), fix the last potential bit to zero and enumerate all 360 potentials. Build each layer directly as a sum of i consecutive entries of a. Its weight over the strip agrees with 2Rs·w(d−w) in every case. Enumerating all 43,674 nontrivial labeled cuts for odd d between 3 and 15 confirms minimum three for the chord banks.

This is a marked graph reconstruction result, not a global arithmetic gluing claim.
