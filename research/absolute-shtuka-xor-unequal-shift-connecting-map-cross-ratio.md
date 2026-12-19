# An exact connecting map is missing from the off-plane XOR rank

[Hadamard's unequal-shift bound](https://github.com/eliottcassidy2000/math/blob/1b836f067b8133512b97588a0c2c689fed6952d3/research/absolute-shtuka-source-xor-height-shift-hyperplanes-and-quota.md) loses up to two local defects away from the exact shift planes. In ordinary finite-dimensional flags, their combination has an exact formula with a connecting map. This is an ordinary model and an extra read to look for in the source, not an evaluation of its off-plane height.

Work over a field with three distinct slopes a_i. Give the address and views coefficient directions (1,0) and (a_i,1) respectively. Let W,U_1,U_2,U_3 be the corresponding scalar subspaces of V. Write
```
A_i = U_i intersect W,   A = A_1+A_2+A_3,
P_i = (U_i+W)/W,         T = P_1 intersect P_2 intersect P_3,
q_i = dim P_i,          w = dim W.
```
Choose a nonzero relation vector k=(k_1,k_2,k_3) for the two-by-three coefficient matrix; all k_i are nonzero. For x∈T choose a lift u_i∈U_i of k_i x and define
```
delta(x) = class of sum_i u_i in W/A .
```
Both relation equations vanish in the quotient. The sum in the displayed definition lies in W, changing lifts alters it only by A, and the resulting map is linear. Scaling k merely rescales delta.

**The exact gap below the same proxy used in the source bound is**
```
(2w + sum_i q_i) - rank = dim T + codim_W A - rank delta
                        = dim T + codim_W(A + lifted image delta).
```
The terms add only when delta vanishes. In general the gap lies between max(dim T,codim_W A) and dim T+codim_W A.

## Proof by two successive projections

After quotienting out the named address column W×0, the view join is the image of
```
⊕ U_i → (V/W) × V,     (v_i) ↦ (sum a_i v_i mod W, sum v_i).
```
Project the second coordinate too. The resulting view span in (V/W)^2 has rank sum q_i−dim T: its kernel from the direct sum of the three projected domains consists exactly of (k_i x)_i with x∈T. The extra image in the second W coordinate comes from lifting precisely those kernel tuples, together with the tuples whose members individually lie in A_i. The latter fill A in that coordinate; the former add the image of delta in W/A. Add back the address dimension w and simplify.

On any exact source shift plane, the named pair already forces T=0 and A=W, so there is no further map to read. Away from those planes, the two scalar quantities alone cannot in general say whether the two defects overlap.

## A sharp cross-ratio witness, invisible to all scalar lattice dimensions

Take V=span(e,w), W=span(w) over Q, and coefficient slopes (0,1,2). For each of the two triples of parameters
```
(t_1,t_2,t_3) = (0,1,2) or (0,1,3)
```
take U_i=span(e+t_i w). In both cases the four marked lines are distinct. Their entire scalar lattice under sum and intersection has the same labelled incidences and dimensions: each two distinct lines meet in zero and span V. The inside and quotient data are also identical: A=0 and T=V/W. Yet k=(1,−2,1), so delta has rank zero in the first chart and one in the second. The same four-column rank is respectively 3 and 4. In particular the proxy gap is 2 and 1, so both ends of the interval are attained. Direct sums of these blocks make the connecting rank take every integer value between zero and the block count while preserving *all* scalar lattice dimensions.

This example uses the coefficient directions themselves, not just their rank matroid. With the address fixed at infinity, the condition delta=0 says the three lift parameters are affine in the three coefficient slopes. It is an explicit relative cross-ratio test for the four named directions. A model that keeps only scalar join/meet ranks, even for every expression in the flags, cannot determine the rank across this seam. Carrying one such marked map is a candidate repair in ordinary geometry; establishing it in the arithmetic source requires separate input.
