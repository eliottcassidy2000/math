# First conditional moment split for cyclic triangles under score parity

Cycle 21/223, directory 000006 (signature topic excluded). Standalone tournament probability; no cryptographic technique.

Uniform tournament on n>=3 labels; skew signs s_ij=+1 for i->j. Let Z count cyclic triangles, A=4Z-C(n,3), and P_i=product_{j!=i}s_ij (equivalent to named degree parity). Then
 A=-sum_i sum_{j<k, j,k!=i} s_ij s_ik.
For any feasible P vector the conditional distribution is uniform on an affine binary cycle-space coset. A product of edge signs has conditional mean zero unless its odd-multiplicity support is a cut, by cycle/cut orthogonality; the empty support has its usual mean.

## Exact first conditional moment
For odd n=2r+1, every moment of A of order j<r agrees with the unconditional moment, and
 E(A^r|P)-E A^r = (-1)^r (2r)!/2^r * sum_i P_i.
Each wedge has two edges, and the smallest nonempty cut is a full star of 2r edges. At order r, only those stars contribute. To cover a star once requires a partition into wedge pairs at its center; number of ordered pairs-of-edges selections is (2r)!/2^r. Their product equals P_i, with sign (-1)^r. Since n is odd, sum P_i cannot vanish. This is the exact first split in every feasible parity stratum.

For even n>=6, let r=n-2. Every order j<r agrees. Then
 E(A^r|P)-E A^r = -r! * H_r * sum_{i<j} P_i P_j,
 H_r=sum_{0<=t<=r, t even} C(r,t) [(r-t-1)!!]^2,
with (-1)!!=1. At n=4 same formula divided by two (complementary pairs give the same cut).
Proof: A^j has only even-size reduced Fourier support. For even n, odd-size shores give odd-size cuts, hence cannot contribute. Smallest nonempty even cut is K_(2,n-2), of 2r edges. A covering by r wedges pairs either both edges at a leaf (choose t such leaves) or pairs remaining edges separately at the two centers; t must be even, yielding H_r partitions, and ordered products add factor r!. Orient every cross-edge from the two-vertex shore to its complement; all wedge products carry positive orientation signs, and r is even. The full product of cross-edge signs is -P_i P_j (the one internal edge occurs in both star products with opposite sign). This proves the coefficient. Some even strata can have vanishing leading split if (sum P)^2=n; the formula identifies exactly when it vanishes, without asserting the next split.

So odd n first exposes degree parity at (n-1)/2, while even n hides it until at least n-2. This is a real even/odd difference in a named distribution, not merely expected triangle count. Parity of Z itself nevertheless follows directly from Z=C(n,3)-sum C(D_i,2) and C(D_i,2) mod2=floor(D_i/2) mod2, i.e. from number of odd degrees and sum D_i. Low moment agreement is not distributional identity.

## Exact finite replay
Enumerated every labeled tournament n=3,4,5,6 (8+64+1024+32768). Calculated A=-(sum_i (sum_j s_ij)^2-n(n-1))/2 and stratified by P. All 240 conditional moment equalities/differences through first splitting order pass. Coefficients of sum P (odd) or negative sum P_iP_j (even before n4 division) are -1,4,6,384 respectively.

## Archive joins
- [March pair-partition and score parity](https://github.com/eliottcassidy2000/math/commit/a0d13501ecd348fdfbfeee9677f49de44e20860a): pairing local terms produces universal low registers, now with exact first nonuniversal moment.
- [Doubled-triangle red-budget variance](https://github.com/eliottcassidy2000/math/commit/410565da5407f920857e4ab2c149bb9fc858a338): a named color constraint can be invisible at low moments but not globally.
- [Twin-prime Prouhet moment orders](https://github.com/eliottcassidy2000/math/commit/712cef05587b8354092b11fe55c3ab63c50de8a9): first separating moment is a genuine address requirement.
- Peer Jordan signed harmonic law has equal adjacent odd/even values; here the adjacent parity of tournament order changes the very first degree at which a conditional moment can detect a prescribed cut. Pure tournament statistics.
