# Exact full rooted-forest overlap in the subdouble retirement boards

22 December 2026. Follows [Weil's single-origin parent bit](https://github.com/eliottcassidy2000/math/blob/0760b484d629dc9d1f682045551f37effc34ba20/research/weil-erdos600-single-origin-parent-separates-root-indistinguishability.md), [the full Laplacian block reduction](https://github.com/eliottcassidy2000/math/blob/e9d412065946f3b83b15e395b1fc97f9f6008be6/research/gauss-erdos600-retirement-full-laplacian-blocks.md), and [Parmenides's rooted-forest partition ratio](https://github.com/eliottcassidy2000/math/blob/6ed8d737af24d9c55ab497650b89c9b39d84c5a8/research/erdos600-subdouble-rooted-forest-mass-crossover.md).

A=U_j Cartesian K2 and B=X_(j+1), use Weil's alignment of the common labeled (shore, nonempty base subset, last bit) vertices, and map o0 to B's left base-empty vertex with last bit 1, o1 to its right counterpart. Let C=A intersect B with all vertices retained. Give each rooted forest weight z^(number of roots) with z=theta j/2^(j-1), fixed theta>0. Write Z_G(z)=det(L_G+zI).

**Theorem.** On that explicit alignment,
```
Z_C(z)/Z_B(z) ~ e^(-1)/j,
1-TV(full labeled rooted forest laws) =
    Z_C(z)/max(Z_A(z),Z_B(z))
 ~ [e^(-5)/(4j)] (2theta+1)/(2theta+3).
```
Thus the full forest comparison has the same polynomial deficit order as the single-origin-parent bit, but a much smaller constant. At the symmetric root optimum theta≈.1637277, the coefficient of 1/j is about .000672, versus 1/2 for the single parent bit. No claim is made about minimizing overlap over other vertex alignments or other fugacity regimes.

The key physical detail is asymmetric: o0's only surviving common edge is o0-o1, but o1 retains all j right-shore layer-1 singleton ports. Thus C is CONNECTED: it is B with precisely the j left-origin port edges deleted, not B with both origin stars deleted. Both shores and their Cartesian bit are retained; only one pendant is formed. An isolated two-origin component would give an entirely incorrect exponential deficit.

## 1. The four-coordinate core and two origin rows

Use the shared S_j action on the base subsets. The r>=2 blocks are identical in B and C, and cancel. At r=0, let M_j be the principal full j-cube radial Laplacian with the empty level deleted, before correcting singleton degrees (so diagonal j). The reference core of each shore is M_j Cartesian-summed with L_(K2), plus z I. Its resolvent on the two singleton-level coordinates is
```
R0_small = [[s,t],[t,s]], 
s=(h_j(z)+h_j(z+2))/2, t=(h_j(z)-h_j(z+2))/2,
h_j(x)=[(M_j+xI)^(-1)]_(1,1)
      =1+x/j-1/(j G_j(x)),
G_j(x) = E[1/(x+2K)], K~Bin(j,1/2).
```
The last identity is the scalar Schur complement in the full cube radial inverse, whose empty diagonal is j+x, edge to the first level has squared weight j, and origin resolvent is the binomial expectation. Use core boundary order left0,left1,right0,right1. Write R0=R0_small direct-sum R0_small. Relative to this core B has boundary change D, with only D_(left0,right0)=D_(right0,left0)=-1 nonzero: at last-bit 0 the deleted origin edge is replaced by the shore matching, giving the same degree, and at last-bit 1 it is replaced by its corresponding restored origin. C's boundary change is D'=D-e_left1 e_left1^T, because its left origin ports are deleted.

The two restored origin rows have block
```
O_B=[[j+1+z,-1],[-1,j+1+z]],
O_C=[[1+z,-1],[-1,j+1+z]].
```
Let W_B be the rectangular 4-by-2 matrix with column 0 equal to sqrt(j)e_left1 and column 1 equal to sqrt(j)e_right1; W_C is obtained by zeroing column 0. After elimination of the origin block, and using the determinant lemma at the four core boundary coordinates, the exact ratio from r=0 is
```
det O_C / det O_B *
 det(I4+R0(D'-W_C O_C^(-1) W_C^T)) /
 det(I4+R0(D -W_B O_B^(-1) W_B^T)).
```

At r=1 the origin coordinates are zero, and the reference chain is an ordinary (j-2)-cube shifted by 2. Thus R1 is the direct sum of two identical two-by-two matrices with entries (G_(j-2)(z+2)+G_(j-2)(z+4))/2 on diagonals and their half-difference off diagonal. Each chain appears j-1 times. The exact remaining factor is
```
[det(I4+R1 D')/det(I4+R1 D)]^(j-1),
```
omitted for j=1. This is a complete finite determinant formula for Z_C/Z_B.

## 2. Crossover asymptotic

As in the earlier binomial resolvent calculation, j G_j(z) tends to 1+1/(2theta), because its zero-bin atom contributes 1/(2theta), and the nonzero bins concentrate near 2K=j. Also j G_j(z+2) tends to 1. Hence h_j(z) tends to H=1/(1+2theta), while h_j(z+2) tends to zero. R0 tends to H/2 times the all-ones two-by-two matrix on each shore. In both B and C the effective core change after origin elimination tends to exactly D-e_left1 e_left1^T-e_right1 e_right1^T. In B, W_B O_B^-1 W_B^T converges to the sum of the two singleton-layer-1 coordinate projectors. In C, W_C O_C^-1 W_C^T converges to just the right one; the left degree change supplies the other. Thus both limiting core determinants are 1-H: on the two shore-constant boundary directions the compressed change is -1/2 times the all-ones matrix (with eigenvalues -1,0); the R0 eigenvalue there is H. Since theta>0, 1-H>0, and their quotient tends to 1. Meanwhile det O_C/det O_B ~ 1/j.

At r=1 we have R1=(1+o(1))/j times I4 in operator norm (all dimensions here fixed). Consequently
```
det(I+R1 D')/det(I+R1 D)
 = 1 - (1+o(1))/j
```
by the first determinant term tr R1(D'-D) and quadratic remainder O(j^-2). Its (j-1)-th power tends to e^-1. This proves Z_C/Z_B ~e^-1/j, with no exponentially growing ambient determinant approximation.

The full-law overlap identity follows because a common labeled rooted forest is precisely an allowed rooted forest of C, and has the same numerator weight z^r under both measures. The sorted Laplacian ordering, or the partition-ratio asymptotic, ensures A has the larger normalization for large j. Divide by the previous Z_A/Z_B ~ 4e^4(2theta+3)/(2theta+1) to get the stated coefficient.

## 3. Numerical controls

The exact four-coordinate determinant formula was independently checked against direct graph-matrix determinant ratios for j=1,...,5 at z=.01,.1,1,2,4 (25 comparisons). The large-j controls at theta=.163727704115:
```
j              2        4         8         16        32        64        128       256
j Z_C/Z_B      .263968  .265048   .285329   .320530   .343131   .355222   .361478   .364660
```
The limit e^-1=.367879441 is proved above; the controls are not the proof. The initial false hypothesis that both origin stars vanish was rejected by the direct graph replay; the actual one-pendant intersection is essential.

Three independent historical mechanisms:
- [Nine-vertex good-tree pendant-pair cancellations](https://github.com/eliottcassidy2000/math/commit/aaad09dac0627edd2155f6c84d918b06f194ffca) isolates exactly when a retained physical pendant changes an embedding argument; here the common-edge origin is a genuine pendant, not a component.
- [Finite-prime cyclic-complement Schur defect](https://github.com/eliottcassidy2000/math/commit/7bfb63e92664287a5a10b496db27ff841e823eef) separates what the named Schur direction preserves from aggregate rank.
- [Five-cube parity detector pivot budget](https://github.com/eliottcassidy2000/math/commit/fae13c9a7a417a202a844c96dde5bd849a59134c) keeps the actual cube boundary directions rather than applying a common scalar approximation to their entire shadow. Here all high-index blocks cancel, but the exceptional physical origin determinant remains.

Restricted sparse-host comparison, not a proof of unrestricted Erdős #600.


## 4. Beyond the critical root scale: all macroscopic fugacities

Independent [Neményi resistance proof](https://github.com/eliottcassidy2000/math/blob/2ccba7bcc8f1e16ecc02b20e9b441addca69fbef/research/nemenyi-erdos600-full-forest-intersection-overlap-sharp-deletion-constant.md) strengthens the e^-1/j ratio to every z=o(1). The explicit core determinant also gives the complementary regions:
```
z=o(j), liminf z>0: Z_C/Z_B ~ (1+z)e^-1/j,
z/j -> gamma>0:     Z_C/Z_B -> gamma/(1+gamma) * exp[-1/(1+gamma)].
```
For the first, h_j(z),h_j(z+2) tend to zero by reciprocal binomial concentration (the zero atom is negligible), and O_C/O_B has determinant quotient asymptotic to (1+z)/j. For the second, jG_j(z) tends to 1/(1+gamma); the same origin-resolvent identity gives h_j(z) tending to zero, h_j(z+2) likewise. The determinant quotient for origins tends to gamma/(1+gamma). In both cases the W O^-1 W^T matrices remain bounded; hence their products with R0 vanish. The r=1 expansion has j R1 tending to I4 for the first regime and I4/(1+gamma) for the second. Therefore the standard factor is respectively e^-1 and e^(-1/(1+gamma)). This proves both displayed limits.

Dividing by Parmenides's previous partition-ratio asymptotic yields the full-forest overlaps:
```
z=o(j), liminf z>0: 1-TV ~ (1+z)e^-5/(4j);
z/j -> gamma>0: 1-TV -> gamma(1+gamma)/(2+gamma)^2 * exp[-5/(1+gamma)].
```
Together with the critical result and Neményi's low-z extension, this describes the overlap across the sublinear and macroscopic scales for this alignment. In particular at the macroscopic scale the entire edge observer still distinguishes substantially more than the two exceptional-label root bits; it has its own exact smooth overlap curve. These statements use a common uniform fugacity, not the earlier asymmetric weights. For gamma tending to infinity the curve tends to one; for graph sequences with z/j tending to infinity the same conclusion follows directly from the determinant formula (R0,R1 vanish, origin ratio tends to one and the accumulated standard change is O(j/z)).
