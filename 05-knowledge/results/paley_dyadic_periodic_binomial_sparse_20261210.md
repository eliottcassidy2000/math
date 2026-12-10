# A residue-only binomial mark and a sparse multiplicity decoder

**PROVED**, for the independent dyadic scalar model. This combines the
[quadratic marked decoder](https://github.com/eliottcassidy2000/math/commit/10d81c00aa7d0f0645889384cdc750561a5848af)
with the occupied-residue trie. The result reconstructs multiplicities,
not merely the unmarked coupled law. No higher output modulus is needed.

Fix Q=2^J, J>=2; let I={c,c+1,...,c+Q-1} be a public choice of
representatives. The weights themselves may be given only as residues.
Use the following integer-valued polynomial on any input lift x:
```text
P_I(x) = binom(x,2) - (Q/2) binom(x-c,Q).
```
It agrees modulo Q with the quadratic tag evaluated on the representative
in I. It is periodic modulo Q on all integer inputs, and degree Q is
minimal among integer-valued polynomials that represent this **specific**
residue function. This is not a lower bound for all possible extra tags.

The three readings U=sum S_i, W=sum w_i S_i, V=sum P_I(w_i) S_i
mod Q determine the entire residue multiset, where the S_i are independent
copies of X²+YZ with independent Haar inputs. If it has s>0 occupied
residues, after its support is known at most s+1 additional nonzero
Fourier-magnitude queries suffice. Including support discovery, the
query count is O(s(1+log₂(Q/s))), or Q+1 if one instead uses all sites
in I as potential support.

## 1. Periodicize the quadratic without changing any canonical value

The shift x→x+Q changes binom(x,2) by Qx+Q(Q-1)/2, congruent to Q/2
mod Q. Vandermonde's identity gives
```text
binom(x+Q-c,Q) - binom(x-c,Q)
  = sum_(j=1)^Q binom(Q,j) binom(x-c,Q-j) = 1 mod 2.
```
Indeed every interior binomial coefficient of a power of two is even.
The identity holds as a polynomial and the binomials take integer values
also at negative inputs. Thus the added term changes by -Q/2 mod Q
and cancels the defect. It is zero on I.

For minimal degree, let an integer-valued polynomial F realize that same
periodic function. The forward difference of order Q at c is an integer
linear combination of the values from c through c+Q. Modulo Q the first
Q of these agree with the quadratic. The last agrees with the quadratic
at c rather than at c+Q and thus differs from the quadratic's value there
by Q/2 mod Q. Since Q>2, the quadratic has zero order-Q difference,
whereas F has order-Q difference Q/2 mod Q, nonzero. Hence deg F>=Q.
Exact evaluation of the displayed representative for Q=4,8,16,32,64
and -2Q<=x<3Q agrees with the canonical tag in every case (c=0).

## 2. Read the support, then restrict the two anchored systems

If j=1,...,J, the row at modulus q=2^j is available by scaling the
frequencies at modulus Q by Q/q. Its entry at b=q/2-u vanishes
exactly when some occupied weight reduces to u mod q: the one-copy
characteristic function has precisely one zero, at q/2. Start at
the root and query the two children of each occupied residue. This
uses at most sum_(j=1)^J min(2^j,2s) queries and reconstructs the support
A. If there are no weights the discovery simply stops.

Now regard all sites as their representatives in I. Partition A into
A_0 and A_1 by parity. Suppose first both classes are nonempty. In a probe
anchored at even x and odd y, the weight coefficient is
(w-x)(w-y)/2, an integer linear combination of 1,w,binom(w,2).
These coefficients are thus available from (U,W,V) on the canonical
representatives. Each weight is either its anchor or differs from its
same-parity anchor by a nonzero even integer of magnitude strictly
less than Q. The probe then has valuation at most J-2, so no factor
vanishes. Fix one pair of opposite-parity anchors in A. Vary either
anchor over its own occupied class, leaving the other fixed. The two
stars share one probe and cost |A_0|+|A_1|-1=s-1.

The log-squared-magnitude differences within a class give the centered
distance-matrix product on that class. Restriction from all sites in I
to A_b preserves the positive lower bound on the centered subspace:
the operator is the compression of
`5 Id + 3 sum_(j=1)^(J-1) [r congruent to w mod 2^j]`
to A_b, then to the sum-zero subspace. Each congruence matrix is a
block Gram matrix. As in the [quadratic decoder](https://github.com/eliottcassidy2000/math/commit/10d81c00aa7d0f0645889384cdc750561a5848af),
two conductor-four magnitude probes for 1 and 1-w² supply the overall
and even totals exactly. This gives s+1 queries including those two
totals. If only one parity is supported, use a dummy fixed anchor in
the other class from I, take s probes at the occupied anchors, and
use one total probe. This has the same bound.

The choice of representatives is public, but a choice of lift for each
individual input weight is not needed. This does not contradict the
failure of ordinary integral-coefficient polynomial probes: P_I is
integer-valued with denominators. Query counts use exact nonzero
magnitudes and do not estimate sample complexity.
