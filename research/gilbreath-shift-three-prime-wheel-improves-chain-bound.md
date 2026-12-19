# The mod-3 wheel limits depth-three first-hit chains

The [integer shift-three stencil](https://github.com/eliottcassidy2000/math/blob/edd6dd4d49640dea23268bc85de8de4fb875a095/research/gilbreath-shift-three-threshold-chain-sharp.md) gets strictly stronger at depth three when the top row consists of prime half-gaps. Consider k+1 marks three columns apart which first exceed B at depth three in a block of consecutive primes all greater than 3. Then
```
k + floor(k/2) ≤ B−1      if B ≡ 0 mod 3;
k + floor(k/3) ≤ B−1      otherwise.
```
These bounds need no cap on the unmarked gaps. They apply even to an admissible gap template and do not assert sharpness or a bound at larger depths.

Indeed, consecutive marked top-row heights a,d satisfy a>d. They are positive half-gaps, so the total drop across k seams is at most B−1. Call a seam tight if d=a−1. The cited exact stencil forces the three half-gaps across that seam to be a,a+B,a+2B. The genuine gap offsets are twice the partial sums; since 2 is invertible mod 3, work in half-gap coordinates. The four prime offsets in one tight seam relative to its start are
```
0, a, 2a+B, 3a+3B ≡ 0 mod 3.
```
Thus consecutive tight seams begin at the same residue. If 3 divides B, even one tight seam with a nonzero mod 3 hits all three residues, impossible for primes >3. In particular two successive tight seams are forbidden, since their a values are consecutive integers. If 3 does not divide B, any three successive tight seams encounter both a=B and a=−B mod 3. Their second positions alone supply both nonzero offsets, in addition to the common zero offset. So three successive tight seams are forbidden.

Partition the k seams into consecutive blocks of length two or three respectively. Each complete block has a nontight seam, whose drop is at least two. The total drop is therefore at least the left-hand side of the displayed bound. The arithmetic saving occurs on the original gap coordinates only: at deeper rows one cannot apply prime admissibility directly to the derived stencil.
