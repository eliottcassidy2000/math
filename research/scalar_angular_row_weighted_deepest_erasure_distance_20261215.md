# Row-weighted angular erasures: a sharp distance at the deepest lifted layer

The [one-digit layer code](https://github.com/eliottcassidy2000/math/blob/a068ac94145aef2a67f09b57b827b5b14ead93a6/research/scalar-angular-row-weighted-all-depth-erasure.md) and [exact pair saving](https://github.com/eliottcassidy2000/math/blob/bd463b2eda3eab16b26d05c9daa215afc73a2bd3/research/ramanujan_angular_row_weighted_exact_two_mark_seam.md) distinguish conductor weights on the output from the transpose. Here the marked output convention is **row-weighted** throughout.

Let B=(Z/p^b)^2, j be the angular weight exponent, k=p−1−j, and let d be the deepest layer we allow to move. At every depth e<=d require the change to have form p^(b+e−1−ℓ)u_e, for integral u_e, and require at least one unit entry of u_d. At e>d all changes are zero. Assume 1<=ℓ<=d<=b, so all the given powers are nonnegative. The exact minimum number of changed marks is
```text
2,             when d>ℓ;
k+2=p+1−j,     when d=ℓ.
```
For d=ℓ all minimum patterns are confined to depth d. If d>=2, their k+2 marks lie in a **single sibling fiber immediately below depth d−1**, with a nonzero scalar multiple of the usual truncated Vandermonde kernel as the leading amplitudes. At d=1 every set of k+2 projective directions can support a minimum pattern. Higher-digit corrections may be chosen on those very same marks.

## The triangular inverse tests

The reciprocal matrix Y divided by p^(2b−1) is the inverse. Use the alternating pairing, with a compatible generator on each projective reduction, for the inverse test (a change of dual coordinates). For a row of reciprocal depth f, the column at depth e contributes
```text
p^(t−1) F_t(u_e projected to depth t) modulo p^ℓ,   t=f+e−b>0 .
```
Here projection sums the amplitudes on fibers, and F_t is the table of ω^k of the determinant divided by p^(t−1), zero unless the division is integral and the residue nonzero. A term with t<=0 is zero. This follows by substituting the amplitude into the depth-f row weight p^(f−1). Since the column generators use compatible charts, lower-depth tables are constant on the same named fibers, not merely proportional.

At reciprocal depth f=b−d+t, 1<=t<=ℓ, depth d has the largest t in this sum. Subtract two row reads over the same projective parent of depth t−1 when t>=2. All shallower-depth terms cancel *exactly*. After dividing by p^(t−1) and reducing mod p, the polynomial from depth d is therefore constant on each parent fiber. At t=1 there are no shallower terms and its elementary polynomial must vanish. If there are no other changed depths, the polynomial at every t must vanish rather than merely be constant.

For t>=2 the alternating pairing isolates a single parent fiber on each side. In suitable affine coordinates its row polynomial is a fixed nonzero scalar times sum_v u(v)(v−x)^k, where u(v) is the projected fiber sum. Because k<p, constancy is equivalent to vanishing of the first k moments (degrees 0,...,k−1); vanishing also removes the degree-k moment. For t=1 the elementary projective table has every k+1 columns independent by homogeneous interpolation. These statements are residue tests. When using a matching construction below, we also verify the full integral inverse.

## Minimum and structure at the boundary d=ℓ

If only depth d changes and at most k+1 marks move, the t=1 test forces all projected amplitudes mod p to be zero. At t>=2 the vanishing fiber polynomial gives k+1 independent moment tests on at most k+1 children in any fiber. Thus all projections vanish mod p, including at t=d where projected marks are the actual marks, contradicting a unit. If there is a change at another depth and fewer than k+2 total marks, at most k of them are at depth d. The constancy test still gives k independent moments, which is enough for the same contradiction.

With exactly k+2 total marks, a mixed-depth minimum could therefore only use k+1 at depth d and one shallower mark at depth e. Set t0=d−e+1>=2. On the row at t=t0 that shallower mark first has an elementary column. Its amplitude must be divisible by p^(t0−1): the entire depth-d contribution is already divisible by that power and the elementary column has a unit. After dividing, the top fiber polynomials are constant. A nonzero such constant requires at least k+1 nonzero child sums by the k moment tests, so the top contribution can be nonzero on at most **one** parent fiber. The elementary column of the single shallow mark is nonzero on p distinct mod-p directions, so it cannot be balanced by that contribution. Hence the shallow amplitude is divisible by p^t0. It then cannot affect the top mod-p test at *any* subsequent t, because its relative exponent in each row is at least t. The purely top-layer vanishing argument now again forces all actual amplitudes at d to have zero residue. This eliminates mixed-depth minima, even ones using a higher correction at the shallow mark.

For a pure minimum, take the first t with a nonzero projected amplitude mod p. If t>=2, the moment tests require k+2 distinct children in one parent, consuming all the marks; for t=1 there must be k+2 distinct directions. If t<d, at t+1 each of those t-level parents would have just one marked descendant with nonzero amplitude, which cannot give a vanishing polynomial. Therefore t=d. This proves the support classification and the leading amplitudes are the one-dimensional kernel of the k+1 moment rows.

For construction at d>=2, choose k+2 distinct children in one depth-(d−1) parent; their moment-kernel vector has all entries nonzero mod p. Lift its entries to integers with **sum exactly zero** (adjust one by a multiple of p). Every t<d then cancels integrally since all columns project to the same generator. At t=d the required congruence after factoring p^(d−1) is only mod p, and the moments give it. All t>d are automatically invisible at precision ℓ=d. At d=1 use a homogeneous projective dependence, since only the elementary mod-p test is present. For p=3,b=d=2 the three siblings (1,0),(1,3),(1,6) can change by 3,3,−6. This is one more required mark than the depth-2 one-digit pair 9,−9.

## The two-mark regime

For d>ℓ, take two distinct depth-d marks with the same projection through depth ℓ, and lift their amplitudes as +1,−1. All inverse contributions cancel exactly for t<=ℓ; those with t>ℓ carry p^ℓ. A single mark cannot move because the first visible reciprocal row has a unit coefficient in its normalized elementary column. This agrees with the exact pair-prefix calculation.

The deepest-layer hypothesis is part of the result: allowing deeper outputs to move only at higher digits may give additional helpers for a shallower leading change. This note does not classify that different question, or the transpose, and it is not a projective Lean transfer.

The [concurrent single-layer solution](https://github.com/eliottcassidy2000/math/blob/7df603743206af71bec1ec2ec82e72cf59afda2b/research/scalar-angular-balanced-single-layer-multidigit-erasure.md) agrees on the single-layer distance. The added statement here is that allowing shallower layers cannot lower the distance or even supply a boundary-minimum pattern. For an independent check, I enumerated all supports of size up to three and amplitude residues in the triangular inverse tests at p=3,b=d=2: twelve size-two supports at ℓ=1 and four size-three supports at ℓ=2, all pure at depth two.

## No boundary-top primitive change past ℓ=d

The [exact support quotient](https://github.com/eliottcassidy2000/math/blob/96dd069c7255a7fbdaf57c19fc238cd3c8d89687/research/scalar-angular-exact-support-all-quotient-depths.md) identifies the whole attainable layer supported at depths <=d as p^(b−d) times the row-weighted angular image for (Z/p^d)^2. Its row of depth e is already divisible by p^(e−1), so every attainable change in that row is divisible by p^(b−d+e−1). In particular at depth d this is p^(b−1). A primitive amplitude at relaxed exponent b+d−1−ℓ would violate that divisibility whenever ℓ>d. This completes the deepest-layer threshold for all meaningful relaxation amounts, allowing any mix of shallower support.
