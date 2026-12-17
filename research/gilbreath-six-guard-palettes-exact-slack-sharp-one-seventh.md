# The exact six-guard slack and its sharp one-seventh ceiling

The [geometric deficit chart](https://github.com/eliottcassidy2000/math/blob/dd295fedad1c0522634e613df8ff7099458eca16/research/gilbreath-two-hit-balanced-palette-geometric-slack.md) and [unbounded additive slack](https://github.com/eliottcassidy2000/math/blob/f48e5b9bb61fa2f04f5e27a253598d12bd87b1c6/research/gilbreath-two-hit-unbounded-balanced-palette-slack.md) leave a relative question. For six guards, **the geometric extra span is always less than one seventh of the largest guard whenever the palette can fit as two-hit; the constant 1/7 is sharp even for prime palettes admissible at every odd wheel prime**. Here *geometric* means minimize before imposing wheel constraints. The family proving sharpness attains that minimum even under the full odd wheel. The statement is not about the minimum cycle span when the prime palette itself is free to change.

## Exact formula before the wheel

Write the six distinct deficits from the largest length M in actual slot units, with a fixed balanced split A={0,a,L}, B={b,c,d}, where a<L and b<c<d. Then the optimal geometric width for this split is
```
W = M + max(0,b−a).
```
If several splits are possible, take the least width over them. In the alternating order (0,b₀,a₁,b₁,a₂,b₂), the left coordinates (relative to the left end of the M edge) are 0,b₀,a₂−b₂. Right deficits from M are 0,a₁−b₀,b₂. This follows by alternately adding the deficits across the shores and using balance. Neither list has a duplicate: e.g. a₂−b₂=b₀ would imply a₁=b₁, impossible by disjointness. The exact extra width for this order is (b₂−a₂)₊+(b₀−a₁)₊. To minimize, leave the largest B element in the unused middle position b₁; match b with a and c with L (uncrossing the positive-part costs cannot increase their sum). Balance forces c<L because c+d≥2L would exceed a+L even before counting b. This gives the formula. For a legal two-hit embedding the width must also be strictly below twice the smallest guard; if this geometric minimum fails that test, no wheel-constrained realization can rescue it.

If δ=b−a>0, then L=b+c+d−a>3δ and L is the largest deficit. Legal two-hit width implies M+δ<2(M−L), or M>2L+δ>7δ. This proves the strict universal upper bound on the relative geometric slack; δ/(M+δ)<1/8 if the denominator is final width instead.

## Prime palettes approach the ceiling

Fix an integer t≥3. In units of D, take A={0,1,3t+2} and B={t,t+1,t+2}. The split with 0 in A is unique: without 3t+2 the other two elements would sum to at most 2t+3, too little. Thus δ=(t−1)D. Look in the open cone (7t+3)D<M<(7t+4)D, D>0, with D≡0 mod 30 and M≡1 mod 30 (any residue coprime to 30 serves). The six forms M−uD for u in the palette are pairwise nonproportional in the two variables. There is no local obstruction: at primes dividing 30 all forms are 1; at other primes there are at most six forbidden M residues per fixed D, fewer than the prime. For each fixed t, the [Green–Tao linear-forms theorem](https://annals.math.princeton.edu/2010/171-3/p08), made unconditional at finite complexity by the [Green–Tao–Ziegler inverse theorem](https://annals.math.princeton.edu/2012/176-2/p11), supplies all-six-prime pairs in dilates of a compact two-dimensional subregion inside the cone. This avoids needing any control on the starting-to-step ratio of a Green–Tao progression. Taking t large gives δ/M→1/7.

One exact simple cycle at minimum width, in cyclic vertex order, is
```
(t−1)D, M+(t−1)D, 2tD, M−(t+2)D, 0, M−D.
```
Each edge is one of the chosen primes; by the strict lower cone wall each exceeds half the resulting width. At primes 3 and 5 the respective shores collapse to two residues total; with six vertices, every prime at least 7 necessarily misses a residue. Thus the witness is full-odd-wheel admissible. Explicit check: t=100,D=600,M=422069 gives guards 422069, 421469, 362069, 361469, 360869, 240869 (trial division suffices). The exact minimum width is 481469, or 59400 extra, and the smallest guard still strictly exceeds half the width. For the number-theoretic side, these are prime guard lengths and modularly admissible vertices, not consecutive prime sites or a Gilbreath wall solution.
