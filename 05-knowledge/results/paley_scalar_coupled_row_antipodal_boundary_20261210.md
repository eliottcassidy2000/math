# One coupled Fourier row: the antipodal multiplicity boundary

**PROVED**, for the independent dyadic scalar model at a fixed finite
level. This continues the [coupled-row decoder](paley_scalar_weight_collision_joint_unit_read_20261210.md).
The [unmarked inverse problem](https://github.com/eliottcassidy2000/math/commit/80c6591db76e7e3d2fecdba265c1bf4fcc857339)
and [its phase criterion](https://github.com/eliottcassidy2000/math/commit/a7db5ddc6699e306c33c130ca136576ff3c4fce8)
are different: here the observer marks the same variables with the unweighted sum.

Let S_i be independent copies of X²+YZ with independent Haar inputs in Z₂.
Set W=sum_i w_i S_i, U=sum_i S_i (weights are finite in number and may
repeat). At level J>=2 work modulo N=2^J. Call two residues antipodal if
they differ by N/2. Then:

1. If the support of the weight residues contains no antipodal pair, the
   magnitudes of the single row E exp(2πi(W+bU)/N) recover every
   multiplicity. This requires separation modulo N/2, rather than modulo
   N/4. It does not recover integer lifts of the residues.
2. Whenever both residues of an antipodal pair are occupied, transferring
   four copies between them is invisible even to the **entire joint law**
   of (W,U) mod N, provided both remain occupied. For support consisting
   of one antipodal pair, the law determines exactly the total count and
   the count at either specified residue modulo four (in addition to the
   support). Four is sharp.

## 1. Read an ultrametric distance matrix

Write φ(t)=E exp(2πitS/N). The scalar calculation in the coupled-row note
gives one zero, at N/2. For effective conductor 2^j with j>=2 it gives
|φ(t)|²=2^(1-3j); φ(0)=1. The row is the product of φ(w_i+b), so its
zero locations determine the support A even when there are antipodal
pairs.

In the case with no antipodal pair all samples at b=-u, u in A,
are nonzero. The negative base-two logarithm of the squared row
magnitude there equals (Dm)_u, where m lists the multiplicities and
D(u,u)=0, D(u,v)=3(J-v₂(u-v))-1 for distinct u,v in A. The exponent
uses the valuation of the nonzero residue, so it is well-defined.

For a support of size at least two, D is invertible. To see it, let
P_k be congruence modulo 2^(J-k+1), restricted to A, for k=1,...,J.
Then D is a positive sum of the separation matrices of these
partitions, with coefficients 2 for k=1 and 3 for k>=2. Indeed a
pair of conductor 2^j is separated for exactly k=1,...,j.
For any vector y with coordinate sum zero, the quadratic form of
a separation matrix is minus the sum of the squared block sums of y.
Since P_1 is the singleton partition, yᵀDy<0 for every nonzero such y.
If Dx=0, write x=y+c·1 with y of sum zero. Then
yᵀDy=c²·1ᵀD1. The right-hand side is positive unless c=0; the
left-hand side is nonpositive and vanishes only at y=0.
Consequently x=0. Solving Dm recovers the multiplicities. For singleton
support u, one reading at b=-u+N/4 has squared magnitude 32^(-m_u);
empty support is detected by the absence of zeros.

## 2. Four copies can hide from all frequencies

The joint characteristic function at (a,b) is the product of
φ(aw_i+b). For an antipodal pair u,u+N/2 the two arguments are
identical when a is even. When a is odd, write them as t,t+N/2.
If t=0 or N/2 then one factor vanishes; it still vanishes after the
transfer, since both residues remain occupied. Otherwise their effective
conductors agree, 2^j with j>=2, and the odd numerators differ by
2^(j-1).

For an odd numerator r write G_j(r) for the normalized sum of
exp(2πirx²/2^j) over x mod 2^j. Translating x by 2^(j-2) gives
```text
G_j(r+2^(j-1)) / G_j(r) = exp(-2πi·r·2^(j-4)).
```
The cross term of the translation is (-1)^x=(-1)^(x²), and the
constant term yields the displayed factor. The YZ contribution is the
same positive 2^(-j) for both arguments. The ratio is therefore a
primitive fourth root at j=2, equals -1 at j=3 and equals 1 for
j>=4. Raising it to the fourth power cannot change a coefficient.
This proves invisibility by finite Fourier inversion and works with
arbitrary other weights left fixed.

For exactly this pair, choose a=1, b=-u+N/4. The magnitude is
32^(-(m_u+m_(u+N/2))/2), recovering the total. At fixed total,
transferring d copies changes that same coefficient by a primitive
fourth root to the d-th power, recovering the individual counts
modulo four. In particular five copies of 0 and one of N/2 give
the same joint law as one copy of 0 and five of N/2. The intermediate
splits do not. As separate exact controls at N=4,8,16, enumerate
the N³ triples to get the integer histogram for S and convolve the
bins (wS,S) for all six copies in the displayed pair example.
The equal histograms and the three unequal intermediate splits all
agree with the Fourier test.


## 3. Exact coupled phase test for simultaneous antipodal transfers

This tests changes that preserve the total at every antipodal pair, not
arbitrary changes of those totals. Fix a support A and choose one
representative u of each **full** pair {u,u+N/2} in A. Move d_u copies
from u to u+N/2 simultaneously, keeping all occupied counts positive.

For each x mod N such that x+N/2 is **not** in A, form the following
linear congruence modulo four:
```text
sum over full pairs u of c_x(u) d_u = 0 (mod 4),

c_x(u) = -r mod 4  if u-x = r N/4 with r odd;
          2         if J>=3 and u-x = r N/8 with r odd;
          0         otherwise.
```
The entire joint law is preserved **if and only if** all these
congruences hold. Notably each equation has at most one odd coefficient
and at most two coefficients equal to 2.

Proof. Frequencies with a even cannot distinguish the transfers. For
a odd, write b=-ax. The original and changed coefficient both vanish
exactly when x+N/2 belongs to A. Otherwise the ratio from pair u is
the fourth-root phase in Section 2, with its argument numerator
multiplied by a. This raises the phase to the a-th power both at
conductor 4 and at conductor 8, since a is odd. The congruence is
therefore both necessary (take a=1) and sufficient for all primitive
W rows. The bound on the row support follows because the two
quarter-period points form one antipodal pair and the four odd
eighth-period points form two.

For a move at just u the exact invisibility period is consequently:
- **4**, if at least one of u±N/4 is absent;
- **2**, if both quarter-period neighbors are occupied, J>=3, and
  at least one of the four odd eighth-period neighbors is absent;
- **1**, otherwise.

In the middle case masked conductor-four probes leave only signs.
In the last case every potentially informative probe is masked.
This explains both the pair and the fully occupied quartet at J>=3,
and applies with arbitrary other occupied residues and multiplicities.

## Boundary and next test

If the original distinct weights were already distinct mod N, increasing
to 2N makes their residue support antipode-free. The finite-level
collision is then resolved by Section 1. At fixed level, the remaining
inverse question is whether the pooled antipodal totals can themselves be
recovered in a mixed or saturated support; Section 3 isolates the exact
phase problem only after those totals are fixed.
