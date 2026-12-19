# Pollock symmetry charts: tetrahedral and triangular blocks remove the local obstructions

Use the [cubic solid/parity comparison](https://github.com/eliottcassidy2000/math/blob/24d51dd70c570ba666a6431a4c7fccfb91e5147d/research/erdos-cubic-parity-three-five-and-square-sum-tetrahedron.md) to replace an antipodal pair chart by two genuinely different orbits. The four sign vectors of product +1 are the vertices of a tetrahedron inside the cube. Their centered projections retain the cubic product term; adjoining a centered triple retains a second cubic. This matters for Pollock: the old centered-pair divisibility by B is no longer forced. These are exact local theorems and a finite chart census, not proofs of global representation.

## Seven octahedrals: a 4+3 chart

Write O(n)=(2n³+n)/3 for n>=0. The four slots are B+x+y+z, B+x−y−z, B−x+y−z, B−x−y+z. The other three are B+u, B+v, B−u−v. Let Q3=x²+y²+z² and QA=u²+uv+v². Summing O across these slots gives
```
       7 O(B) + 8 B Q3 + 4 B QA + 16 xyz − 2uv(u+v).
```
The tetrahedral orbit contributes quadratic sum 4Q3 and cubic sum 24xyz. The triangle contributes 2QA and −3uv(u+v), respectively. This explains why averaging away the cubic terms would give a weaker chart. Since uv(u+v) is even, the sum is 7O(B) mod 4, and O(B)=B mod 4.

**Claim.** For fixed B, this one chart represents every locally allowed value modulo every modulus: for every integer R and m>=1 its residual divided by four takes value R modulo m. If B>=3m, the modular certificate uses nonnegative indices and can realize each such residue by an actual sum within 36 Bm²+20m³ of 7O(B).

For odd p dividing B, set x=y=1, u=v=0. The residual is 2B(2+z²)+4z; its derivative is 4 mod p, so every residue lifts. If p does not divide B, take x=v=0: the residual becomes 2B(y²+z²)+Bu². For target R not zero mod p take u=0; for target zero take u=1. In both cases y²+z² is required to be a nonzero field value. Such a value is always a sum of two squares (each square set has (p+1)/2 elements, and translating the other set forces an intersection). At least one variable has unit derivative, giving all p-power lifts. For 2, put x=y=z=0, u=1 and v=2w. The residual is B(1+2w+4w²)−w(1+2w), a bijection on the binary residue rings since it has unit slope mod 2 and odd derivative. Each simple lift follows by varying the chosen variable by a multiple of the current prime power.

Combine the coordinates by CRT, choosing v modulo twice the dyadic modulus so that the expression uv(u+v)/2 retains the correct residue; the other coordinates can also be chosen modulo 2m. All can be represented with magnitude at most m. This makes the four tetrahedral offsets at most 3m and the three triangular offsets at most 2m in magnitude. Bounding Q3 and QA by 3m² each gives the displayed size estimate. For a target N, the only fixed-center congruence is B≡−N mod 4.

## Five tetrahedrals: a 4+1 chart

For T(n)=n(n+1)(n+2)/6, the same tetrahedral orbit plus singleton w gives
```
       4 T(B) + 2(B+1) Q3 + 4xyz + T(w).
```
For every fixed B this chart is locally universal at every prime, and CRT combines the local charts. At 2 take x=y=z=0 and w=2t+1. Then T(w)=(2t+1)(t+1)(2t+3)/3 has unit slope mod 2 and odd derivative, so it is onto every binary residue ring.

At odd p, fix w and work with target R=(N−4T(B)−T(w))/2 for (B+1)Q3+2xyz. If p divides B+1, setting x=y=1 gives a unit linear term in z mod p. Otherwise put b=B+1 mod p, a unit. For nonzero R mod p take x=0 and solve b(y²+z²)=R regularly. For R=0 and p>=5 choose nonzero x≠±b; the binary form b(y²+z²)+2xyz is nondegenerate and must represent the nonzero value −bx². Diagonalizing over F_p reduces to intersection of the two scaled square sets, and a nonzero value has nonzero gradient. At p=3 where b is a unit, pick w=0 or 1 to ensure R≠0 mod 3, then use the nonzero method. The polynomial T(w) has a well-defined residue if w is specified modulo 3 times a local 3-power, sufficient for CRT. This local theorem has no requirement that the same prime-field witnesses provide a small-height integer solution.

## Integer checks and the genuine remaining gap

The octahedral chart represents the target 808959 that escaped earlier pure-dyadic equal-center pairs, with B=29 and slots (91,13,9,3 | 4,6,77): the summands are (502411,1469,489,19 | 44,146,304381). The tetrahedral chart also represents it, with B=42 and slots (79,35,27,27 | 161). These are distinct geometries from the earlier mixed-center repair, not new proofs that the target is representable.

Exact enumeration over 1..30000 with nonnegative indices gives 2726 misses for the octahedral chart (including 29934) and 257 for the tetrahedral chart (including 25713). To reproduce, center B up to 7O(B)<=30000 or 4T(B)<=30000, using convexity on nonnegative indices. Enumerate 0<=y<=x<=2B, −y<=z<=y and discard negative slots; coordinate permutations and paired sign flips justify this reduction. For the octahedral triple enumerate nonnegative sorted indices with sum 3B; for the tetrahedral singleton use all indices with value at most 30000. Mark all sums of the two block lists. For example, the chart misses 29934, which is the sum O(1)+O(1)+O(16)+O(20)+O(32). Independently, Brady proved the seven-octahedral statement for targets past exp(10^7), see [Sums of seven octahedral numbers](https://arxiv.org/abs/1509.04316). The [five-tetrahedral archive's density-one result](https://github.com/eliottcassidy2000/math/commit/b95bcefb2f982f793dfdefab72cc6765e6c53486) is likewise not an all-target result.

What remains is simultaneously enforcing the target integer and a height/positivity window, or supplying additional charts that close the misses. Local solvability is not an all-target theorem, and the finite census explicitly refutes sufficiency of either one chart.
