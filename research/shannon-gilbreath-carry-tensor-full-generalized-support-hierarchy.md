# Exact generalized support hierarchy of the Gilbreath comparison tensor

This answers a stronger two-error question than the minimum single-mask weight. Use [Ramanujan's mod-four carry tensor](ramanujan_gilbreath_mod_four_pascal_carry_tensor.md) and [the permanent anchored face bound](gilbreath_carry_tensor_permanent_anchored_face_floor_20261214.md). At dyadic depth 2^k the possible active sign masks form C_k=E^(⊗k), where E is the binary even-line [3,2,2] code. It is also the map from a length-2^k binary transition word to its parity on every binary cube face. The earlier minimum support is 2^k for one nonzero mask.

Let d_k(r) be the least number of locations occupied by the union of supports of an r-dimensional subspace of C_k. Then the **entire generalized weight hierarchy** is
```
d_k(r) = Σ_(i=0)^(r−1) 2^(k−popcount(i)),    0≤r≤2^k.
```
In particular d_k(2^j)=2^(k−j)3^j. Leaving half of the top parity information free makes at least two thirds of the comparison locations uncertain; leaving one quarter makes at least four ninths uncertain. The result holds for arbitrary linear observations, not just raw coordinate erasures or independent sign masks.

## 1. An interval lemma for the binary carry weights

Set w(i)=2^(−popcount(i)). For equal integer-length intervals [s,s+L) and [s+L+ε,s+2L+ε), ε=0 or 1, the first weight sum is at most twice the second:
```
Σ_(s≤i<s+L) w(i) ≤ 2 Σ_(s+L+ε≤i<s+2L+ε) w(i).
```
Use induction on the binary depth of the largest index, with w(2i)=w(i), w(2i+1)=w(i)/2. Split each interval by parity. If L is even, each parity subinterval has equal length on the divided indices; each pair is adjacent or has gap one. If L is odd and ε=1, the starts have the same parity and again the divided pairs are adjacent or have gap one. These cases follow immediately by induction, with the parity weight factors unchanged. The only remaining case is adjacent intervals of odd length L=2h+1.

If s=2a, put B=Σ_[a,a+h)w, D=Σ_[a+h+1,a+2h+1)w and z=w(a+h). Twice the left weight is 3B+2z, twice the right weight is 3D+z. The required inequality is B≤2D, an inductive gap-one instance. If s=2a+1, write A=Σ_[a,a+h+1)w, B=Σ_[a+1,a+h+1)w, C=Σ_[a+h+1,a+2h+2)w, D=Σ_[a+h+1,a+2h+1)w. Twice the left is A+2B and twice the right is 2C+D. By induction A≤2C, B≤2D, and D≤C, giving A+2B≤2C+4D≤4C+2D. The zero-length subintervals and the single-bit base are immediate. This proves the lemma at every scale.

## 2. Lower bound by slicing a joint subspace

Slice U≤C_k on one ternary axis, obtaining projection spaces U₀,U₁,U₂≤C_(k−1) of dimensions r₀,r₁,r₂. Since slice 2 is the sum of slices 0 and 1, any pair of projections jointly determines the tensor, so r_i+r_j≥r. Order the three dimensions with s the smallest. If s≥ceil(r/2), monotonicity alone bounds the support by d_(k−1)(floor(r/2))+2d_(k−1)(ceil(r/2)) (for r even all equal). Otherwise the other dimensions are ≥r−s. With t=floor(r/2), u=ceil(r/2), apply induction and the interval lemma:
```
d_(k−1)(s)+2d_(k−1)(r−s)
  ≥ d_(k−1)(t)+2d_(k−1)(u).
```
Indeed subtract the right, and the two differences are equal-length weight intervals [s,t) and [u,r−s), adjacent or separated by one. Their common scale 2^(k−1) cancels. For even r the bound is 3d_(k−1)(r/2). For odd r it is d_(k−1)(t)+2d_(k−1)(t+1). These are exactly the recurrences of the displayed closed weight hierarchy from w(2i),w(2i+1). The base k=0 is one unconstrained bit.

## 3. Simultaneous sharpness at every rank

Use the elementary code vectors (1,0,1) and (0,1,1) as a systematic basis and tensor their choices in binary integer order. Let U_r be the span of the first r basis tensors. Slicing on the least significant axis gives spaces U_u, U_t, U_u, because the first two are nested and the XOR projection equals the larger. Therefore its occupied locations satisfy equality in exactly the preceding recurrence. This gives one nested flag of sharp witnesses for *all* ranks, not a different arbitrary tensor for each bound.

For example k=4, r=1,2,3,4,8,16 give weights 16,24,32,36,54,81. For k=16, an uncertainty subspace of rank 16,384 (one fourth of the 65,536 transition bits) necessarily affects at least 4/9 of the 43,046,721 comparison locations, i.e. 19,131,876 locations. Even if the unknown raw parity bits are correlated in an arbitrary linear subspace, no lower support is possible.

## 4. Exact shared-index bookkeeping and scope for the wall

Given any affine class of raw transition words with r independent remaining binary directions, the variable mask locations are the support of its image subspace U, so the theorem is an exact lower bound on variable comparison reads under such coarsening. On the other hand, for the joint high-bit pairing ⟨mask,sign⟩, all variation in the unknown mask is mediated by *r* linear combinations of the sign bits (choose a basis of U). Both facts are essential: the support union can be very large while the shared-index channel is small. This is a concrete finite arithmetic-tensor geometry distinction, not an assertion that every inequality sign in an actual prime cone can be freely chosen; the actual signs remain linked by integer absolute differencing. It gives a sharp way to organize additional parity and quotient observations in a coarse-seed certificate. A global prime adjacency or integer-height estimate is still required for Gilbreath itself.

The structural connections are:
- [Arithmetic tensor geometry marked-block entropy](marked_block_matrix_gluing_two_error_entropy_rate_20261213.md): a tensor cut's raw support and effective shared-index dimension are different budgets. Here we compute the exact support hierarchy rather than asserting that planar spectral cost alone proves an arithmetic height bound.
- [Curried Euler/Zeckendorf seam](../05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md): both recursive axes keep one shared boundary choice; in the carry code the two nested slices force the third, and the weight is a digit-count sum rather than a count of unmarked paths.
- [The relay network's two strict halves and grounded cycle lattice](shannon-relay-network-zero-cost-component-full-order.md): a marginal projection is insufficient to determine the joined object; any two slices identify the entire tensor, which is precisely the rank inequality used in the lower bound.

The interval inequality and recurrence were also checked against all admissible rank-split pairs through k=11 (finite check supplements the proof).