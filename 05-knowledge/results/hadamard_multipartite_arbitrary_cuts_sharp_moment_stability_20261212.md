# Sharp-exponent stability for arbitrary multipartite cuts

[Euler's step-function question](https://github.com/eliottcassidy2000/math/commit/76471bed9d26165158b72c71dd58f320e5ebe5cb) and [Kaczynski's global cut proof](https://github.com/eliottcassidy2000/math/commit/ca7253029b208a94ecef4cb01dfa41b990807899) give the right representation for a quantitative reconstruction. The estimate below works with arbitrary nonconsecutive cuts and ties.

Let x,y be sorted lists of k positive part weights in [0,1], with matching total and matching prefix sums at h distinct proper cuts. Write d=k−h≥2, let
```
δ=max_(2≤j≤d) |Σx_i^j−Σy_i^j|,    W=Σ|x_i−y_i|.
```
Then **W≤C(k,h) δ^(1/d)**. The exponent cannot be improved uniformly over h-cut selections. Since the clique counts determine the power sums by Newton identities, the result gives stability from the retained low clique counts if the degree marks are exact. It does not treat noisy prefix marks.

## Limit the oscillation

Within each cut block J, write D_J(t)=#${x_i≤t}−#${y_i≤t} on that block, and G_J(t)=∫_0^t D_J. The G_J have compact support on the line, because block totals agree. A nonzero block of length L has at most L−2 sign changes in G_J: each rank contributes a constant-sign interval to D_J, and intervals of opposite sign never overlap, by the ordering in both lists. Thus D_J has at most L−1 changes. Integrating a nonzero step function to a function vanishing at both ends removes at least one change; the successive excursions have derivative signs alternating between departure and return.

The block hulls can overlap only between neighboring blocks. A positive overlap between nonneighboring hulls would put all x of an intervening block strictly above all its y, or vice versa, contrary to its equal total. If consecutive hulls overlap because the left x endpoint extends beyond the first right y endpoint, both D_J and D_(J+1) are nonpositive on the overlap. The left primitive is nonnegative there (it is a tail integral to its vanishing endpoint); the right primitive is nonpositive there. Consequently replacing the two pieces by their sum splices them with at most one crossing, in their prior left-to-right sign order. The reflected overlap has the reversed signs. Counting local changes plus interfaces shows G=Σ G_J has at most d−2 sign changes; removing a zero block does not worsen this count because it removes at least one list position. This is the qualitative cut argument, with a sign-change budget we can now spend quantitatively.

## Recover the whole lists with a polynomial probe

Put D=ΣD_J. Opposite-sign rank intervals do not overlap globally either, so ∫|D|=W. The primitive G is piecewise affine with at most q=2k+1 pieces, vanishes at 0 and 1, and is k-Lipschitz. On some affine interval its variation is at least W/q, so |G|≥W/(2q) at some point. There is an interval of length L₀=W/(4kq) in [0,1] on which |G|≥W/(4q).

Let z₁,…,z_s correspond to the sign changes of G, with 0≤s≤d−2. Choose the overall sign of Q(t)=∏(t−z_j) so QG≥0 everywhere. Remove from the selected interval each radius L₀/[4(s+1)] neighborhood of a zero z_j; their total length is less than L₀/2. On what remains, each factor has size at least L₀/[4(s+1)]. Hence
```
∫ QG ≥ W/(4q) · (L₀/2) · [L₀/(4(s+1))]^s .
```
Meanwhile, integrating the polynomial moments twice gives
```
∫ t^j G(t) dt = [Σx_i^(j+2) − Σy_i^(j+2)] / [(j+1)(j+2)].
```
The coefficients of Q have absolute sum at most 2^s, as all its roots are in [0,1]. Thus ∫QG≤2^s δ. Combining gives W^(s+2)≤C(k,h)δ. As W≤k and s+2≤d, this also gives the stated bound for W^d.

For sharpness of the exponent over h-cut patterns, use one block of length d plus h singleton blocks. Two distinct simple positive-rooted degree-d polynomials differing only in the constant term yield two lists agreeing in power sums through d−1 but differing in degree d. Shrink the two root lists by the same factor λ and translate them into a small interior interval avoiding the identical singleton parts. The block sum still agrees. Then W is of order λ but δ is of order λ^d. The placement can realize the required consecutive cuts. Whether more separated cut patterns improve the exponent is a different question.
