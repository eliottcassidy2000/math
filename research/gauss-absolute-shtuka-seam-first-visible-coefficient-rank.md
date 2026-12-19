# A marked flag seam can hide until any prescribed coefficient rank

The ordinary three-view median seam in [Euler's split theorem](https://github.com/eliottcassidy2000/math/blob/b87e8b71a07edf29cdba765cc5b84bbd9400abe8/research/absolute-shtuka-xor-median-gate-two-independent-defects.md) admits one simultaneous section. With more views the exact obstruction is linear, and can be invisible to every smaller coefficient rank even allowing tied repeats.

## General rank receipt

Write the ambient space as W⊕Q. For each marked U_i, let A_i=U_i∩W and B_i=proj_Q U_i. Choose a lift f_i:B_i→W so that U_i=A_i+graph(f_i). For any tied coefficient matrix let C_i⊆V be the span of its columns bearing mark i, and write
```
S_in=sum_i C_i⊗A_i,    S_out=sum_i C_i⊗B_i,
R_C=ker(⊕_i C_i⊗B_i→V⊗Q).
```
The exact rank is dim S_in + dim S_out + rank of the map
```
R_C → (V⊗W)/S_in,   (r_i) ↦ sum_i (id⊗f_i) r_i mod S_in.
```
Indeed the projection of the joined space is S_out, and its intersection with V⊗W consists of S_in plus the lift of those relations. Changes of f_i by maps into A_i do not change the map. A global section eliminates all such effects. The obstruction to a section is the class of sum f_i on ker(⊕B_i→Q), modulo sums of restrictions of maps B_i→A_i.

## Rational-normal curve witness

For any d≥2 take W=Q=K^d over the rationals (or an infinite field), and m=2d distinct t_i. Use a column b_i=(1,t_i,...,t_i^(d−1)), its same-coordinate row l_i, B_i=K b_i, and A_i=ker l_i. Pick U_i by specifying l_i(f_i(b_i))=a_i, where a_i=0 at all but the final mark and a_m=1. Then A_i+A_j=W and B_i∩B_j=0 for distinct marks, just as in the three-view seam.

A simultaneous section would require a matrix f:Q→W with l_i f b_i=a_i for every mark. The left side samples a polynomial of degree at most 2d−2, and every polynomial of that degree occurs by filling selected matrix positions on the antidiagonals. Every proper collection therefore splits by interpolation. The full collection does not: a polynomial vanishing at the first 2d−1 marks is zero. This also describes the general obstruction dimension m−(2d−1) when m≥2d−1 and the a_i are unrestricted.

More strongly, **every coefficient rank smaller than d is blind to this defect**, even with repeated marks. To see it, a nonzero mixed receipt is witnessed by a linear functional on V⊗W vanishing on S_in, equivalently a map F:V→W* with F(C_i)⊆K l_i. Since B_i is a line, a relation has the shape sum v_i⊗b_i=0, v_i∈C_i. Applying F gives a relation sum z_i l_i⊗b_i=0, where F(v_i)=z_i l_i. Its components are the ordinary Vandermonde moment equations through degree 2d−2. Their kernel is a single line with every coordinate nonzero for any nonzero relation. A detecting functional must see a nonzero z_i because the mixed pairing is sum z_i a_i. It follows that all z_i are nonzero, so im F contains the full span of the l_i, of dimension d. Thus dim V, after restricting to the coefficient span, is at least d.

The rank-d probe is explicit: V=W*, C_i=K l_i, with the contraction pairing on V⊗W. This pairing kills every C_i⊗A_i and reads a nonzero value on the unique Vandermonde relation. Since R_C has dimension 1 for this probe, the extra rank is exactly 1. The split and nonsplit charts have identical inner and outer flags and agree on all probes of rank below d.

For d=2 the first example uses lines b_i=e_1,e_2,e_1+e_2,e_1−e_2, and A_i=annihilator of b_i under the alternating pairing instead of the same-coordinate pairing (equivalent by a fixed change of coordinates). The relation coefficients are (−2,−2,1,1); setting just the fourth lift pairing to 1 gives rank 7 rather than split rank 6 on the four-mark rank-two probe. The higher-rank construction proves this is not just a special four-column accident.

This is an ordinary marked-subspace result. It gives a limitation of bounded *coefficient rank* tests and a test target for an arithmetic overlap core; it does not assert that the pinned source permits these arbitrary charts. Archive lenses: [hidden overlap bits](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) become the mixed connecting map, [Newton baselines](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) separate lower interpolation data from the first missing moment, and [one-anchor-edge tomography](https://github.com/eliottcassidy2000/math/commit/5f2648a397e4bd56154d63d6d49c762297d01c8cd) suggests one named rank-d probe instead of unbounded blind tests.
