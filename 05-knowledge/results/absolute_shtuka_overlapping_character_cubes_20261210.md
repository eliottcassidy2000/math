# Overlapping character cubes remove the odd-rank loss

**PROVED (plus type, \(n\ge6\)).** At the same sharp total rank \(2^{2n}+2n-1+2^n\), the [two-glue character-cube construction](absolute_shtuka_character_cubes_exceed_coarse_ceiling_20261210.md) realizes central displacement \(3\cdot 2^{n-2}\) for both parities of \(n\). In odd \(n\), this doubles the moved-source part from \(2^{n-3}\) to \(2^{n-2}\). This is a lower bound, not a global maximum.

## The address overlap is only an affine line

Use every odd source with first bit zero. As before, \(q_1\) is the common inactive generator at coordinate one. In the positive character block \(\chi(q_1)=1\), the cube \(B_s\) leaves the \(n\) active generator bits free and sets every other inactive bit to the next source bit in the cyclic suffix \(2,\dots,n\). The first inactive bit is fixed to one.

If two suffixes are neither equal nor complementary, the cyclic sequence of their XOR bits contains a transition \(0\to1\). At its start their inactive generator is the same, but the next bits prescribe opposite values for it. Their address cubes therefore miss each other.

If two suffixes are complementary, at coordinates \(2,\dots,n\) each cube fixes exactly the generator bit that the other leaves free. Their joint constraints fix both bits at each such coordinate. At coordinate one the two constraints are identical and the common active bit is free. Thus their intersection consists of exactly two points. Each source has at most one complementary partner. The complement stays in the chosen odd class precisely when \(n-1\) is even. No three cubes meet.

## Private points, not disjoint supports, give independence

As in the original construction, write \(a_s=1_{B_s}\) and \(b_{s,i}=a_s\chi(g_{s,i})\), where \(g_{s,i}\) is active at \(s\). Restrict any purported linear dependence to the points of \(B_s\) outside the other cubes. The restriction is the affine function \(\alpha_s+\sum_i\beta_{s,i}z_i\), zero on at least \(2^n-2\) points. A nonzero affine function on \(\mathbf F_2^n\) has weight at least \(2^{n-1}\), so for \(n\ge3\) the function cannot be supported on the at-most-two shared points. Hence all its coefficients vanish, independently for every \(s\).

This is the exact replacement for the disjoint-support argument. The individual words retain the same weights, all their degree-at-most-two moment sums still vanish, and \(\chi(g)a_s\) is unchanged at every generator. The first enlargement can therefore impose the same relations \(a_s=0\) and \(b_{s,i}=b_{s',i'}\) for arrows arriving at the same even site. Independence makes these precisely the stated bottom identifications, without extra collapses. There are enough independent protected old words for the untouched even sites: \(t(n+1)\le2^{2n-2}\) for \(t=2^{n-2}\), and \(2^{2n-1}-2n-2^{2n-2}\ge2^{n-1}\) for \(n\ge6\).

The first-block rank, common inactive generator, and augmentation-zero lifts are unchanged. In particular the \(q_1\) frame test still reads the pure trivial row, which misses the matched graph, so the second enlargement preserves the obstruction and the local frames. The center detects the whole graph of the \(2^{n-1}\) even sites and \(2^{n-2}\) odd sources, at unchanged rational rank.

**Boundary.** In this chart \(q_1\) detects the obstruction precisely because it is inactive at the selected sources; using both first bits would remove that common guard. The separate [raised-star minus-type construction](https://github.com/eliottcassidy2000/math/commit/bfb24603a43e0613bdbfc72230bd8362c460c298) suggests a two-color extension, but the scalar address argument here does not supply its generator matrices. The transferable test is to compare the shared-point count to the minimum nonzero support size of the local function space, and then check the augmentation readout separately. For example, two designated affine colors on each cube still admit the same private-point independence argument if each color's test functions are independent locally; that observation alone does not give a quaternionic lift.
